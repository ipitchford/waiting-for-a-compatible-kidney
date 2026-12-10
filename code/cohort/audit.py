"""Audit paired replays of a fixed roster. Python 3.10+, no dependencies."""
import argparse
import csv
import json
import re
from collections import Counter, defaultdict
from fractions import Fraction as F
from pathlib import Path

EVENTS = ('matched', 'withdrawn', 'open')
LABEL = re.compile(r'[A-Za-z0-9][A-Za-z0-9_.-]{0,63}')
NUMBER = re.compile(r'[0-9]{1,18}(?:\.[0-9]{1,9})?')


def number(value, name):
    if not NUMBER.fullmatch(value):
        raise ValueError(name+' must be a non-negative decimal time')
    return F(value)


def records(path, header):
    with Path(path).open('r', encoding='utf-8-sig', newline='') as f:
        reader = csv.reader(f, strict=True)
        if next(reader, None) != header.split(','):
            raise ValueError(f'expected header {header}')
        for fields in reader:
            context = f'{header} at line {reader.line_num}'
            if len(fields) != len(header.split(',')) or any(
                    not field or field != field.strip() for field in fields):
                raise ValueError(context + ': malformed or missing field')
            yield context, fields


def load(roster, outcomes, stop, horizon):
    if (stop is None) == (horizon is None):
        raise ValueError('supply exactly one audit window')
    if horizon is not None and horizon <= 0:
        raise ValueError('horizon must be positive')
    entrants = {}
    for ctx, (key, group, t) in records(roster, 'id,group,entry'):
        if not LABEL.fullmatch(key) or not LABEL.fullmatch(group):
            raise ValueError(ctx + ': invalid id or group token')
        if key in entrants:
            raise ValueError(ctx + ': duplicate roster entry')
        entry = number(t, ctx)
        cutoff = stop if stop is not None else entry + horizon
        if cutoff < entry:
            raise ValueError(ctx + ': entry after audit stop')
        entrants[key] = group, entry, cutoff
    if not entrants:
        raise ValueError('empty roster')
    results = {}
    for ctx, (key, arm, event, t) in records(outcomes, 'id,arm,event,time'):
        if key not in entrants:
            raise ValueError(ctx + ': outcome outside roster')
        if arm not in ('A', 'B') or event not in EVENTS:
            raise ValueError(ctx + ': unsupported arm or event')
        if (key, arm) in results:
            raise ValueError(ctx + ': duplicate outcome for an arm')
        group, entry, cutoff = entrants[key]
        time = number(t, ctx)
        if time < entry:
            raise ValueError(ctx + ': time before entry')
        if event == 'open' and time < cutoff:
            raise ValueError(ctx + ': observation ends before cutoff')
        after = event != 'open' and time > cutoff
        status = 'open' if after else event
        results[key, arm] = status, min(time, cutoff)-entry, after
    missing = [sum((k, arm) not in results for k in entrants) for arm in 'AB']
    if any(missing):
        raise ValueError(f'missing arm records (A={missing[0]}, B={missing[1]})')
    return [(g, c-e, results[k, 'A'], results[k, 'B'])
            for k, (g, e, c) in entrants.items()]


def divide(total, count):
    return F(total)/count if count else None


def arm_report(counts, arm):
    def get(field):
        return counts[arm, field]
    n = counts['n']
    m, w, o = (get(e) for e in EVENTS)
    tm, tw, to = (get(e+'_time') for e in EVENTS)
    accrued = (tm+tw+to)/n
    if m+w+o != n:
        raise ArithmeticError('incomplete partition')
    return dict(matched=m, withdrawn=w, unresolved=o, immediate=get('zero'),
                events_after_cutoff=get('after'),
                matched_fraction=F(m, n), matched_mean=divide(tm,m),
                withdrawn_mean=divide(tw,w), unresolved_mean=divide(to,o),
                accrued_total=tm+tw+to, accrued_mean=accrued,
                matched_contribution=tm/n, nonmatched_total=tw+to,
                withdrawn_contribution=tw/n, unresolved_contribution=to/n,
                nonmatched_contribution=(tw+to)/n,
                above_deadline=get('late'), above_fraction=F(get('late'),n),
                above_fraction_full_window=divide(get('late'),counts['full']),
                excess_mean=get('above')/n)


def summary(counts):
    a, b = (arm_report(counts, arm) for arm in 'AB')
    changes = {key:b[key]-a[key] if None not in (a[key], b[key]) else None
               for key in a}
    m = changes['accrued_mean']-changes['nonmatched_contribution']
    if m != changes['matched_contribution']:
        raise ArithmeticError('match-time contribution identity failed')
    parts = {'delta_matched_contribution':m, 'weighted_conditional_change':None,
             'baseline_mean_times_delta_fraction':None, 'residual':None}
    if changes['matched_mean'] is not None:
        lhs = b['matched_fraction']*changes['matched_mean']
        composition = a['matched_mean']*changes['matched_fraction']
        residue = lhs-(m-composition)
        if residue:
            raise ArithmeticError('conditional mean identity failed')
        parts.update(weighted_conditional_change=lhs,
                     baseline_mean_times_delta_fraction=composition, residual=residue)
    return dict(n=counts['n'], windows_beyond_deadline=counts['full'],
                zero_windows=counts['no_window'], A=a, B=b, B_minus_A=changes,
                identity=parts,
                transition_A_to_B={s:{u:counts[s,u] for u in EVENTS} for s in EVENTS})


def analyse(rows, deadline):
    groups = defaultdict(Counter)
    total = Counter()
    for g, window, a, b in rows:
        c = groups[g]
        c['n'] += 1
        c['full'] += window > deadline
        c['no_window'] += window == 0
        c[a[0], b[0]] += 1
        for arm, (event, time, after) in zip('AB', (a, b)):
            c[arm, event] += 1
            c[arm, event+'_time'] += time
            c[arm, 'after'] += after
            c[arm, 'zero'] += (event == 'matched' and time == 0)
            c[arm, 'late'] += time > deadline
            c[arm, 'above'] += max(F(0), time-deadline)
    for counts in groups.values():
        total.update(counts)
    def report(c):
        # Preserve exact arithmetic even when no subjects have an event.
        for arm in 'AB':
            for field in [e+'_time' for e in EVENTS]+['above']:
                c[arm,field] = F(c[arm,field])
        return summary(c)
    return dict(all=report(total), groups={g:report(groups[g]) for g in sorted(groups)},
                omit_one_group={g:report(total-groups[g]) for g in sorted(groups)
                                if total['n']>groups[g]['n']})


def display(report):
    def fmt(v):
        return 'NA' if v is None else f'{float(v):.6g}'
    def show(label,r):
        print(f"\n{label}    n={r['n']}    windows beyond deadline={r['windows_beyond_deadline']}    zero windows={r['zero_windows']}")
        print('arm     match  withdraw    open  instant    f_match  matched_mean    accrued   nonmatch  frac_above     excess')
        for arm in ('A', 'B', 'B_minus_A'):
            x=r[arm]
            metrics = ('matched_fraction','matched_mean','accrued_mean',
                       'nonmatched_contribution','above_fraction','excess_mean')
            print(f"{('B-A' if len(arm)>1 else arm):4}{x['matched']:9}{x['withdrawn']:10}{x['unresolved']:8}{x['immediate']:9}"
                  + ''.join(f"{fmt(x[k]):>{14 if k=='matched_mean' else 11}}" for k in metrics))
        if r['identity']['residual'] is None:
            print('Conditional comparison undefined because at least one arm has no matches.')
        else:
            d=r['B_minus_A']
            print('Exact B-A identity, B match fraction × change in matched mean')
            print(f"  {r['identity']['weighted_conditional_change']} = ({d['accrued_mean']}) - ({d['nonmatched_contribution']}) - ({r['identity']['baseline_mean_times_delta_fraction']})")
        print(f"Late events counted as open at cutoff     A={r['A']['events_after_cutoff']} B={r['B']['events_after_cutoff']}")
    print(report['window'], report['window_time'], '    deadline', report['deadline'])
    print('Times in the input unit. Nonmatch is time contributed per entrant by withdrawals and open cases.')
    print('Above and excess use accrued time. They include withdrawals and unresolved cases.')
    show('All entrants', report['all'])
    for g,r in report['groups'].items():
        show('Group '+g, r)
    for g,r in report['omit_one_group'].items():
        show('Omitting group '+g, r)


def main():
    arg=argparse.ArgumentParser(description=__doc__)
    arg.add_argument('roster')
    arg.add_argument('outcomes')
    choice=arg.add_mutually_exclusive_group(required=True)
    choice.add_argument('--stop',help='absolute end time for every entrant')
    choice.add_argument('--horizon',help='positive elapsed time from each entry')
    arg.add_argument('--deadline',required=True,help='elapsed time from entry')
    arg.add_argument('--json',action='store_true',help='exact fractions encoded as strings')
    a=arg.parse_args()
    try:
        deadline=number(a.deadline,'deadline')
        stop=number(a.stop,'stop') if a.stop is not None else None
        horizon=number(a.horizon,'horizon') if a.horizon is not None else None
        report=analyse(load(a.roster,a.outcomes,stop,horizon),deadline)
        report.update(window='stop' if stop is not None else 'horizon',
                      window_time=stop if stop is not None else horizon,deadline=deadline)
    except (ValueError, OSError, csv.Error) as e:
        arg.error(str(e))
    if a.json:
        print(json.dumps(report,indent=2,default=str))
    else:
        display(report)


if __name__=='__main__':
    main()
