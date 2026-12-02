"""Chain-level uncertainties for the two unrenormalized finite-momentum Wilson densities."""

import csv

from scalar.matched_analysis import batch_array
from scalar.matched_sample import ROOT, chain_means
from scalar.periodic_sample import interval, ratio_interval
from slabs.sample import save, split_rhat


def main():
    root=ROOT.parent/"momentum"
    result=[]
    for path in sorted(root.rglob("nt*.csv")):
        with path.open() as stream:
            rows=list(csv.DictReader(stream))
        metadata={s:int(rows[0][s]) for s in ("nt","L","T","b")}
        for n in range(1,metadata["T"]//(2*metadata["b"])+1):
            fields=[f"c{n}{pair}" for pair in ("aa","au","uu")]
            samples=chain_means(rows,fields)
            report=dict(dataset=str(path.relative_to(root)),**metadata,n=n,chains=len(samples))
            for field,values in zip(fields,samples.T):
                pair=field[-2:]
                report[pair],report[pair+"_lo"],report[pair+"_hi"]=interval(values)
                report["rhat_"+pair]=split_rhat(batch_array(rows,field))
            report["ratio"],report["ratio_lo"],report["ratio_hi"]=ratio_interval(samples[:,0],samples[:,1])
            result.append(report)
            if n<=2:
                print(f'{report["dataset"]:24s} n={n} AA*1e6={1e6*report["aa"]:.4f}'
                      f' [{1e6*report["aa_lo"]:.4f},{1e6*report["aa_hi"]:.4f}]'
                      f' AU/AA={report["ratio"]:.4f} [{report["ratio_lo"]:.4f},{report["ratio_hi"]:.4f}]')
    save(root/"summary.csv",result)


if __name__=="__main__":
    main()
