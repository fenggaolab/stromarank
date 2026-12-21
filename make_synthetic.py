"""Generate a deterministic fixture for the two P/U modes. No patient records."""
from pathlib import Path
import argparse
import numpy as np
import pandas as pd
from stromarank import parameters


def make(out):
    out = Path(out)
    out.mkdir(exist_ok=False, parents=True)
    beta, domain, _ = parameters()
    rng = np.random.default_rng(44839)
    samples = ["S%03d" % i for i in range(1,9)]
    a = pd.DataFrame(rng.normal(6,1,(37,8)).round(5), index=beta.index, columns=samples)
    a.rename_axis("Gene").to_csv(out/"cohort.tsv", sep="\t")
    md = pd.DataFrame({"sample":samples, "patient":["P%02d"%i for i in range(8)],
                       "eligible":[1,1,1,1,1,1,0,1], "time":[1,3,3,5,6,8,None,4],
                       "event":[1,1,0,1,0,1,None,0]})
    md.to_csv(out/"cohort_metadata.tsv",sep="\t",index=False,na_rep="NA")
    y = pd.DataFrame(rng.integers(0,249,(len(domain),6)), index=domain, columns=samples[:6])
    y.rename_axis("Gene").to_csv(out/"tissue.tsv",sep="\t")
    z = pd.DataFrame({"sample":samples[:6],"patient":["T01","T01","T02","T02","T03","T03"],
                      "compartment":["epithelial","stroma"]*3})
    z.to_csv(out/"tissue_metadata.tsv",sep="\t",index=False)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("out", type=Path)
    make(parser.parse_args().out)
