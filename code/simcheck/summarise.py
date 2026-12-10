"""Compute estimates and independent-run jackknife SEs using the standard library."""
import csv
import math
from pathlib import Path
from statistics import fmean, variance
HERE=Path(__file__).resolve().parent

def stats(data,B):
    av=lambda field: fmean(x[field] for x in data)
    h=av("mean_H")
    # Estimate squared mean by independent cross-products of run means.
    # Subtracting the square of the empirical grand mean would bias variance low.
    v=av("second_H")-h*h+variance(x["mean_H"] for x in data)/len(data)
    w=av("cohort_mean_wait_H")
    return {
        "mean_H":h, "mean_E":av("mean_E"), "var_H":v, "p_mean_H":h/B,
        "p_var_H":v/B, "p_mean_W_H":w/B,
        "tail_1":av("beyond_B")/av("cohort_H"),
        "tail_3":av("beyond_3B")/av("cohort_H"),
        "immediate_H_fraction":av("immediate_H")/av("cohort_H"),
        "first_minus_second_H":av("first_minus_second_H"),
        "time_minus_arrival_H":av("time_mean_H")-h,
        "scaled_Little_residual":(w-2*h)/B,
    }

def main():
    with (HERE/'raw.csv').open() as fh:
        rows=[{k:float(v) for k,v in row.items()} for row in csv.DictReader(fh)]
    assert len(set(x["seed"] for x in rows))==len(rows)
    assert all(x["resolved_H"]==x["cohort_H"] and x["beyond_B"]>=x["beyond_3B"] for x in rows)
    results=[]
    for B in sorted(set(int(x["inverse_p"]) for x in rows)):
        d=[x for x in rows if x["inverse_p"]==B]
        R=len(d)
        assert R>=3 and len(set(x["observations"] for x in d))==1
        full=stats(d,B)
        loo=[stats(d[:i]+d[i+1:],B) for i in range(R)]
        rec={"p_H":1/B,"runs":R,"total_arrivals_observed":sum(int(x["observations"]) for x in d),
             "cohort_H":sum(int(x["cohort_H"]) for x in d)}
        for key,val in full.items():
            rec[key]=f"{val:.11g}"
            rec[key+"_se"]=f"{(R-1)/math.sqrt(R)*math.sqrt(variance(x[key] for x in loo)):.7g}"
        results.append(rec)
    with (HERE/'summary.csv').open('w') as fh:
        out=csv.DictWriter(fh,fieldnames=results[0].keys(),lineterminator='\n')
        out.writeheader()
        out.writerows(results)
    for key in full:
        print(key,*(f"{float(x[key]):.7g} ({float(x[key+'_se']):.3g})" for x in results),sep=' | ')
if __name__=="__main__":
    main()
