"""Explore bounded model scenarios for samples without paired treatment trials."""
from .aroma import compare_vectors, project
from .bounded_correction import EPS, PROTECTED_FAMILIES, scenario_score


MAX_RELATIVE_CHANGE = 0.15
STEPS = 5
BEAM_WIDTH = 8


def project_correction(result, target, goal_score):
    """Return an unvalidated estimate; no treatment process or trial evidence is inferred."""
    sample = result["sample"]
    shared = result["common_panel"]
    before = result["shared_projection"]["families"]
    reference = target["projection"]["families"]
    baseline = target["score"]
    common = result["matrix_mode"] == "common_threshold"
    protected = PROTECTED_FAMILIES & before.keys()
    edge_baselines = tuple(scenario_score(before, reference, i) for i in (0, 2))
    gaps = {family: abs(values[1] - reference[family][1]) for family, values in before.items()}

    rows = sample["rows"]
    measured = {key: rows[key]["value"] for key in shared if rows[key]["status"] == "measured"}
    limits = {}
    for key, value in measured.items():
        reference_value = target["rows"][key]["value"]
        bound = value * MAX_RELATIVE_CHANGE
        shift = max(-bound, min(bound, reference_value - value))
        if abs(shift) > EPS:
            limits[key] = shift
    adjustable = tuple(limits)
    start = (0,) * len(adjustable)
    scores = {start: (baseline, 0.0)}
    rejected = set()

    def evaluate(levels):
        if levels in scores:
            return scores[levels]
        if levels in rejected:
            return None
        adjusted = rows.copy()
        burden = 0.0
        for key, level in zip(adjustable, levels):
            if level:
                value = measured[key]
                new_value = value + limits[key] * level / STEPS
                adjusted[key] = dict(rows[key], value=new_value)
                burden += abs(new_value - value) / max(value, new_value, 1.0)
        after = project(dict(sample, rows=adjusted), shared, common=common)["families"]
        if any(abs(after[family][1] - reference[family][1]) > gap + EPS
               for family, gap in gaps.items()) or any(
                   new > old + EPS for family in protected
                   for new, old in zip(after[family], before[family])
               ):
            rejected.add(levels)
            return None
        for index, old in zip((0, 2), edge_baselines):
            new = scenario_score(after, reference, index)
            if old is None or new is None or new < old - EPS:
                rejected.add(levels)
                return None
        similarity = compare_vectors(after, reference)
        if similarity is None or similarity["score"] < baseline - EPS:
            rejected.add(levels)
            return None
        point = similarity["score"], burden
        scores[levels] = point
        return point

    # Try all-compound moves, then explore selective moves across the whole panel.
    for level in range(1, STEPS + 1):
        if adjustable:
            evaluate((level,) * len(adjustable))
    frontier = [start]
    for _ in range(STEPS * len(adjustable)):
        following = {}
        for levels in frontier:
            for index, level in enumerate(levels):
                if level >= STEPS:
                    continue
                neighbor = levels[:index] + (level + 1,) + levels[index + 1:]
                point = evaluate(neighbor)
                if point is not None:
                    following[neighbor] = point
        if not following:
            break
        frontier = sorted(following, key=lambda levels: (-following[levels][0], following[levels][1], levels))[:BEAM_WIDTH]

    better = [levels for levels, (score, _cost) in scores.items() if score > baseline + EPS]
    meets_goal = [levels for levels in better if scores[levels][0] >= goal_score - EPS]
    if meets_goal:
        chosen = min(meets_goal, key=lambda levels: (scores[levels][1], sum(level > 0 for level in levels),
                                                    -scores[levels][0], levels))
    elif better:
        chosen = min(better, key=lambda levels: (-scores[levels][0], scores[levels][1], levels))
    else:
        chosen = start
    score, burden = scores[chosen]
    shifts = {key: limits[key] * level / STEPS for key, level in zip(adjustable, chosen)}
    measurements = {}
    for key in shared:
        row = rows[key]
        if row["status"] == "ND":
            measurements[key] = dict(status="ND", lod=row["lod"], compound=row["name"], unit="ug/L")
        else:
            value = measured[key]
            change = shifts.get(key, 0.0)
            measurements[key] = dict(status="measured", compound=row["name"], before=value,
                                     after=value + change, delta=change, unit="ug/L")
    return dict(evidence="model_estimate", before=baseline, after=score, delta=score-baseline,
                changes=[row for row in measurements.values() if abs(row.get("delta", 0)) > EPS],
                measurements=measurements, relative_cap=MAX_RELATIVE_CHANGE, burden=burden,
                goal_score=goal_score, goal_reached=score >= goal_score-EPS)
