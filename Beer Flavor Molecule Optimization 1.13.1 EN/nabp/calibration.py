"""Estimate additive concentration effects using paired independent batch records."""
from collections import defaultdict
from math import isfinite
from statistics import mean


def learn_action_levels(records, sample, context):
    """Fit per-level mean deltas and validate with leave-one-batch-out errors.

    The calibration envelope is the observed min/max before concentration for
    each monitored compound. No recommendations for untested action levels.
    """
    groups = defaultdict(lambda: defaultdict(dict))
    for row in records:
        if row["context"] != context:
            continue
        key = row["action"], row["level"]
        batches = groups[key][row["compound"]]
        if row["batch"] in batches:
            raise ValueError(f"중복 실험행: {row['action']} / {row['level']:g} / {row['compound']} / {row['batch']}")
        batches[row["batch"]] = row["before"], row["after"]-row["before"]
    if not groups:
        return [], ["일치하는 공정 조건 ID의 실험이 없습니다."]

    models, notes = [], []
    for (action, level), compounds in sorted(groups.items()):
        batch_sets = [set(batches) for batches in compounds.values()]
        shared_batches = set.intersection(*batch_sets)
        if len(shared_batches) < 3:
            notes.append(f"{action} / {level:g}: 같은 성분을 측정한 독립 배치가 최소 3개 필요합니다.")
            continue
        after, envelope, validation = {}, {}, {}
        for key, batches in sorted(compounds.items()):
            if key not in sample:
                notes.append(f"{action} / {level:g}: 샘플의 {key} 농도 미측정.")
                break
            paired = [batches[batch] for batch in sorted(shared_batches)]
            before = [record[0] for record in paired]
            start = sample[key]
            if not min(before) <= start <= max(before):
                notes.append(f"{action} / {level:g}: {key} 시작 농도가 실험 범위를 벗어났습니다.")
                break
            effects = [record[1] for record in paired]
            errors = [abs(delta-mean(effects[:i]+effects[i+1:])) for i, delta in enumerate(effects)]
            mae, baseline_mae = mean(errors), mean(abs(v) for v in effects)
            if baseline_mae != 0 and mae >= baseline_mae:
                notes.append(f"{action} / {level:g}: {key}에서 무변화 기준보다 예측 오차가 작지 않습니다.")
                break
            estimate = start + mean(effects)
            error_bound = max(errors)
            if estimate-error_bound < 0 or not isfinite(estimate+error_bound):
                notes.append(f"{action} / {level:g}: {key} 예측 오차 범위가 유효한 농도를 벗어났습니다.")
                break
            after[key] = estimate
            envelope[key] = [estimate-error_bound, estimate+error_bound]
            validation[key] = dict(mae=mae, no_change_mae=baseline_mae, max_error=error_bound,
                                   start_range=[min(before), max(before)])
        else:
            models.append(dict(action=action, level=level, context=context, after=after, envelope=envelope,
                               validation=validation, batch_count=len(shared_batches),
                               envelope_kind="observed_max_leave_one_batch_out_error"))
    return models, notes
