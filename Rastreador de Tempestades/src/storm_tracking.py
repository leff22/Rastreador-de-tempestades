"""Macro-scale storm-system tracking used to stabilize individual core headings."""
from copy import deepcopy
from datetime import datetime
import math

import numpy as np
from pyproj import Geod
from scipy.optimize import linear_sum_assignment
from shapely import transform
from shapely.geometry import shape

from .storm_detection import AREA_TRANSFORM

GEOD = Geod(ellps="WGS84")


def _displacement(start, end):
    bearing, _, distance = GEOD.inv(start["lon"], start["lat"], end["lon"], end["lat"])
    angle = math.radians(bearing)
    return distance * math.sin(angle), distance * math.cos(angle), distance


def _overlap(left, right):
    area = min(left.area, right.area)
    return left.intersection(right).area / area if area > 0 else 0.0


class StormSystemTracker:
    """Track connected >= storm_threshold systems independently of intense cores."""

    def __init__(self, config):
        self.config = config
        self.active = {}
        self.next_uid = 1

    def update(self, storms, timestamp):
        cfg = self.config
        self.active = {
            uid: item for uid, item in self.active.items()
            if (timestamp - item["timestamp"]).total_seconds() / 60 <= cfg.max_gap_minutes
        }
        previous = list(self.active.values())
        geometries = [
            transform(shape(storm["geometry"]), AREA_TRANSFORM, interleaved=False)
            for storm in storms
        ]
        scores = np.zeros((len(previous), len(storms)), dtype=float)
        for i, old in enumerate(previous):
            elapsed = (timestamp - old["timestamp"]).total_seconds() / 60
            for j, new in enumerate(storms):
                distance = _displacement(old["storm"]["centroid_lonlat"], new["centroid_lonlat"])[2]
                if elapsed <= 0 or distance / elapsed * 0.06 > cfg.max_centroid_speed_kmh:
                    continue
                area_ratio = min(old["geometry"].area, geometries[j].area) / max(
                    old["geometry"].area, geometries[j].area, 1.0
                )
                spatial_score = math.exp(-distance / max(cfg.max_centroid_speed_kmh * elapsed / 0.06, 1.0))
                scores[i, j] = max(_overlap(old["geometry"], geometries[j]),
                                   0.35 * spatial_score * area_ratio)

        assigned = {}
        if scores.size:
            rows, cols = linear_sum_assignment(-scores)
            assigned = {int(j): int(i) for i, j in zip(rows, cols) if scores[i, j] >= 0.05}

        motions = {}
        for j, storm in enumerate(storms):
            i = assigned.get(j)
            if i is None:
                uid = self.next_uid
                self.next_uid += 1
                history = []
            else:
                old = previous[i]
                uid = old["storm"]["storm_track_uid"]
                history = deepcopy(old["storm"].get("macro_history", []))
            history.append({**storm["centroid_lonlat"], "timestamp": timestamp.isoformat()})
            history = history[-3:]
            motion = self._motion(history)
            storm.update(storm_track_uid=uid, macro_history=history, macro_motion=motion,
                         macro_association="birth" if i is None else "matched")
            self.active[uid] = {"storm": deepcopy(storm), "geometry": geometries[j], "timestamp": timestamp}
            motions[storm["detection_id"]] = motion
        return motions

    def _motion(self, history):
        if len(history) < 3:
            return None
        vectors = []
        for before, after in zip(history[-3:-1], history[-2:]):
            minutes = (datetime.fromisoformat(after["timestamp"]) -
                       datetime.fromisoformat(before["timestamp"])).total_seconds() / 60
            if minutes <= 0 or minutes > self.config.max_gap_minutes:
                return None
            east, north, distance = _displacement(before, after)
            vectors.append((east / minutes, north / minutes, distance, minutes))
        weights = np.array([1.0, self.config.motion_recent_weight])
        velocity = np.average(np.array(vectors)[:, :2], axis=0, weights=weights)
        speed = float(np.hypot(*velocity))
        mean_speed = float(np.average([math.hypot(v[0], v[1]) for v in vectors], weights=weights))
        coherence = min(1.0, speed / max(mean_speed, 1e-9))
        mean_distance = float(np.mean([v[2] for v in vectors])) / 1000
        if mean_distance < self.config.motion_min_displacement_km or speed < 1e-6:
            return None
        return {
            "bearing_deg": float(math.degrees(math.atan2(velocity[0], velocity[1])) % 360),
            "speed_kmh": speed * 0.06, "direction_coherence": coherence,
            "direction_spread_deg": math.degrees(math.acos(coherence)),
            "confidence": "moderate" if coherence >= self.config.motion_min_coherence else "low",
            "observed_intervals": 2, "uses_future_data": False,
            "source_timestamps": [point["timestamp"] for point in history],
            "direction_method": "macro_storm_weighted_two_intervals",
        }


def _angular_difference(first, second):
    return abs((first - second + 180) % 360 - 180)


def reconcile_motion(core_motion, macro_motion, config):
    """Blend core motion with its parent storm heading, favoring macro on conflict."""
    if macro_motion is None or macro_motion["confidence"] != "moderate":
        return core_motion
    if core_motion is None:
        result = dict(macro_motion)
        result.update(direction_source="macro_storm_only", macro_bearing_deg=macro_motion["bearing_deg"])
        return result
    difference = _angular_difference(core_motion["bearing_deg"], macro_motion["bearing_deg"])
    macro_weight = config.macro_conflict_weight if difference >= config.macro_conflict_angle_deg else config.macro_direction_weight
    core_weight = 1.0 - macro_weight
    core_angle, macro_angle = math.radians(core_motion["bearing_deg"]), math.radians(macro_motion["bearing_deg"])
    east = core_weight * math.sin(core_angle) + macro_weight * math.sin(macro_angle)
    north = core_weight * math.cos(core_angle) + macro_weight * math.cos(macro_angle)
    bearing = macro_motion["bearing_deg"] if math.hypot(east, north) < 1e-8 else math.degrees(math.atan2(east, north)) % 360
    result = dict(core_motion)
    result.update(
        bearing_deg=float(bearing),
        direction_coherence=max(core_motion["direction_coherence"], macro_motion["direction_coherence"]),
        confidence="moderate", direction_source="macro_storm_blended",
        macro_bearing_deg=macro_motion["bearing_deg"], core_bearing_deg=core_motion["bearing_deg"],
        macro_weight=macro_weight, macro_conflict_deg=difference,
    )
    return result
