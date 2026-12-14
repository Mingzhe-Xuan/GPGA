"""Validate complete-grid results for strong reference effects."""
import json
import numpy as np
from .collection import fixed_query_reference_omissions
from .study import complete_range
from .strong_blend import PRIMARY, COMPARATORS


def _qualified_mse(row):
    flag = row['qualified']
    if type(flag) is not bool:
        if flag not in ['True', 'False']:
            raise ValueError('Explicit original qualification required')
        flag = flag == 'True'
    truth = json.loads(row['truth']) if isinstance(row['truth'], str) else row['truth']
    truth = np.asarray(truth, float)
    if truth.ndim != 1 or len(truth) < 2 or not np.isfinite(truth).all() or np.any(truth < 0) or abs(truth.sum()-1) > 1e-12:
        raise ValueError('Complete original RNA scoring truth required')
    if not flag:
        if row['MSE'] not in [None, '']:
            raise ValueError('An ineligible fit cannot have an observed MSE')
        return None
    prediction = json.loads(row['prediction']) if isinstance(row['prediction'], str) else row['prediction']
    q = np.asarray(prediction, float)
    value = float(row['MSE'])
    if (q.shape != truth.shape or not np.isfinite(q).all() or np.any(q < 0) or abs(q.sum()-1) > 1e-6
            or not np.isfinite(value) or abs(value-float(np.mean((q-truth)**2))) > 1e-12):
        raise ValueError('Every qualified original prediction and MSE must replay')
    return value


def validated_effects(summary, anchors, deletions, rule):
    donors, methods = rule['donors'], [PRIMARY, *COMPARATORS]
    if (summary['original_donors'] != list(donors) or summary['methods'] != methods
            or any(summary[k] is not False for k in ['population_confidence_interval',
                'independent_deletion_replicates_claimed', 'successful_subset_ranges_produced',
                'primary_refits_repeated'])):
        raise ValueError('Original finite-reference design and explicit inference limits required')
    conditions = sorted({r['condition'] for r in anchors})
    if (len(conditions) != rule['conditions_per_donor']
            or (rule.get('conditions') is not None and set(conditions) != set(rule['conditions']))):
        raise ValueError('All original query conditions required')
    expected = {(d, c, m) for d in donors for c in conditions for m in methods}
    if (len(anchors) != len(expected) or {(r['donor'], r['condition'], r['method']) for r in anchors} != expected
            or len({r['case_id'] for r in anchors}) != len(donors)*len(conditions)):
        raise ValueError('Every exact unique original anchor row required')
    required = {(o, d, c, m) for o in donors for d, c, m in expected if d != o}
    if len(deletions) != len(required) or {(r['omitted'], r['donor'], r['condition'], r['method']) for r in deletions} != required:
        raise ValueError('Every original deletion, query and method including failures required')
    for row in anchors + deletions:
        _qualified_mse(row)
    for rows, size in [(anchors, len(donors)), (deletions, len(donors)-1)]:
        for row in rows:
            if (str(row['empirical_copies']) != '1'
                    or not np.isfinite(float(row['weight']))
                    or abs(float(row['weight'])-1/(size*len(conditions))) > 1e-14):
                raise ValueError('Original equal donor/condition weights and single identities required')
    for donor in donors:
        for condition in conditions:
            rows = [r for r in anchors if (r['donor'], r['condition']) == (donor, condition)]
            if len({r['truth'] if isinstance(r['truth'], str) else json.dumps(r['truth']) for r in rows}) != 1:
                raise ValueError('The same original query truth is required for all methods')
    original_rmse = {}
    for method in methods:
        values = [_qualified_mse(r) for r in anchors if r['method'] == method]
        if any(v is None for v in values):
            raise ValueError('Every original anchor must have replayed successfully')
        original_rmse[method] = float(np.sqrt(np.mean(values)))
        if (not np.isfinite(summary['original_RMSE'][method])
                or abs(original_rmse[method]-summary['original_RMSE'][method]) > 1e-12):
            raise ValueError('Original full-source macro score replay failed')
    effects, comparisons = {}, []
    for comparator in COMPARATORS:
        pair = [PRIMARY, comparator]
        before = [r for r in anchors if r['method'] in pair]
        after = [r for r in deletions if r['method'] in pair]
        fixed = fixed_query_reference_omissions(before, after, donors, pair)
        cohort = []
        for omitted in donors:
            selected = [r for r in after if r['omitted'] == omitted]
            values = {m: [_qualified_mse(r) for r in selected if r['method'] == m] for m in pair}
            scores = {m: float(np.mean(v)) if all(x is not None for x in v) else None for m, v in values.items()}
            complete = all(v is not None for v in scores.values())
            cohort.append(dict(omitted=omitted, complete=complete, method_MSE=scores,
                delta_MSE=scores[PRIMARY]-scores[comparator] if complete else None,
                delta_RMSE=float(np.sqrt(scores[PRIMARY])-np.sqrt(scores[comparator])) if complete else None))
        effects[comparator] = dict(fixed_original_queries=fixed, whole_cohort_deletion=cohort)
        for estimand, rows in effects[comparator].items():
            comparisons.append(dict(comparator=comparator, estimand=estimand, planned_deletions=len(donors),
                complete_deletions=sum(r['complete'] for r in rows),
                delta_MSE_range=complete_range([r['delta_MSE'] for r in rows], len(donors)),
                delta_RMSE_range=complete_range([r['delta_RMSE'] for r in rows], len(donors))))
    if comparisons != summary['comparisons']:
        raise ValueError('Every declared range and completion count must replay from all query rows')
    expected_contexts = len(donors)**2*len(conditions)
    if (summary['exact_completed_primary_contexts_reused'] != expected_contexts
            or summary['new_native_author_calls'] != 2*expected_contexts):
        raise ValueError('The complete original primary/native fitting grid is required')
    return dict(dataset=summary['dataset'], original_RMSE=original_rmse, effects=effects,
                comparisons=comparisons, all_original_rows_scored=True,
                population_confidence_interval=False, successful_subset_ranges_produced=False)
