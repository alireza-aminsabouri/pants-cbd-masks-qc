"""
CBD mask QC for PanTS / AbdomenAtlas-style labels.

Usage (Colab):
  !pip -q install nibabel scikit-image scipy pandas matplotlib tqdm
  !python cbd_qc.py --root /content/PanTS_labels --out qc_out

Two label layouts are handled:
  A) one file per class: <case>/segmentations/common_bile_duct.nii.gz   (AbdomenAtlas style)
  B) one combined file : <case>/*label*.nii.gz or <case>.nii.gz, value 7 = CBD (PanTS class map)
Check your folder first and use --mode if auto-detect picks the wrong one.
"""
import argparse, glob, os
import numpy as np, pandas as pd, nibabel as nib
from scipy import ndimage as ndi
from skimage.morphology import skeletonize
from tqdm import tqdm

CBD_ID, LIVER_ID, PANC_ID, GB_ID = 7, 14, 17, 11   # PanTS class map. Map by NAME for other datasets.

def find_cases(root, mode):
    if mode in ("auto", "perclass"):
        f = sorted(glob.glob(os.path.join(root, "**", "common_bile_duct.nii.gz"), recursive=True))
        if f:
            return "perclass", f
    f = sorted(glob.glob(os.path.join(root, "**", "*.nii.gz"), recursive=True))
    return "combined", f

def load(path):
    img = nib.load(path)
    return np.asanyarray(img.dataobj), img.header.get_zooms()[:3]

def dist_to(mask, other, sp):
    """min distance (mm) from mask voxels to other structure"""
    if mask.sum() == 0 or other.sum() == 0:
        return np.nan
    dt = ndi.distance_transform_edt(~other, sampling=sp)
    return float(dt[mask].min())

def analyse(path, mode):
    lab, sp = load(path)
    vox = float(np.prod(sp))
    if mode == "perclass":
        cbd = lab > 0
        d = os.path.dirname(path)
        def other(name):
            p = os.path.join(d, name + ".nii.gz")
            return (load(p)[0] > 0) if os.path.exists(p) else np.zeros_like(cbd)
        liver, panc, gb = other("liver"), other("pancreas"), other("gall_bladder")
        case = os.path.basename(os.path.dirname(d))
    else:
        cbd, liver, panc, gb = lab == CBD_ID, lab == LIVER_ID, lab == PANC_ID, lab == GB_ID
        case = os.path.basename(path).replace(".nii.gz", "")
    r = dict(case=case, spacing_x=sp[0], spacing_y=sp[1], spacing_z=sp[2], n_vox=int(cbd.sum()))
    r["volume_mm3"] = r["n_vox"] * vox
    r["is_empty"] = r["n_vox"] == 0
    if r["is_empty"]:
        return r
    cc, n = ndi.label(cbd, structure=np.ones((3, 3, 3)))
    sizes = np.bincount(cc.ravel())[1:]
    r["n_components"] = int(n)
    r["largest_cc_frac"] = float(sizes.max() / sizes.sum())
    z = np.where(cbd.any(axis=(0, 1)))[0]
    r["z_extent_mm"] = float((z.max() - z.min() + 1) * sp[2])
    r["n_slices_with_cbd"] = int(len(z))
    sk = skeletonize(cbd)
    r["centerline_vox"] = int(sk.sum())
    r["centerline_mm_approx"] = float(sk.sum() * np.mean(sp))
    dt = ndi.distance_transform_edt(cbd, sampling=sp)
    r["mean_radius_mm"] = float(dt[sk].mean()) if sk.any() else np.nan
    r["dist_to_liver_mm"] = dist_to(cbd, liver, sp)
    r["dist_to_pancreas_mm"] = dist_to(cbd, panc, sp)
    r["dist_to_gallbladder_mm"] = dist_to(cbd, gb, sp)
    r["inside_liver_frac"] = float((cbd & liver).sum() / cbd.sum())
    return r

def flags(df):
    f = pd.Series("", index=df.index)
    ne = df[~df["is_empty"]]
    lo, hi = ne.volume_mm3.quantile([0.01, 0.99])
    f[df.is_empty] += "EMPTY;"
    f[(~df["is_empty"]) & (df.volume_mm3 < lo)] += "TINY;"
    f[(~df["is_empty"]) & (df.volume_mm3 > hi)] += "HUGE;"
    f[(df.n_components > 1)] += "FRAGMENTED;"
    f[(df.dist_to_pancreas_mm > 20)] += "FAR_FROM_PANCREAS;"
    f[(df.dist_to_liver_mm > 40)] += "FAR_FROM_LIVER;"
    f[(df.mean_radius_mm < 1.0)] += "VERY_THIN;"
    return f

def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--root", required=True)
    ap.add_argument("--out", default="qc_out")
    ap.add_argument("--mode", default="auto", choices=["auto", "perclass", "combined"])
    ap.add_argument("--limit", type=int, default=0, help="only first N cases (test run)")
    a = ap.parse_args()
    os.makedirs(a.out, exist_ok=True)

    mode, files = find_cases(a.root, a.mode)
    if a.limit:
        files = files[: a.limit]
    print(f"layout={mode}, cases={len(files)}")
    rows = []
    for p in tqdm(files):
        try:
            rows.append(analyse(p, mode))
        except Exception as e:
            rows.append(dict(case=p, error=str(e)))
    df = pd.DataFrame(rows)
    df["is_empty"] = df["is_empty"].fillna(False).astype(bool)
    df["qc_flags"] = flags(df)
    df.to_csv(os.path.join(a.out, "cbd_per_case.csv"), index=False)

    ne = df[~df["is_empty"]]
    s = {
        "cases": len(df),
        "empty_cases": int(df.is_empty.sum()),
        "empty_pct": round(100 * df.is_empty.mean(), 2),
        "fragmented_pct_of_nonempty": round(100 * (ne.n_components > 1).mean(), 2),
        "volume_mm3_percentiles(1,5,25,50,75,95,99)": ne.volume_mm3.quantile([.01, .05, .25, .5, .75, .95, .99]).round(0).tolist(),
        "mean_radius_mm_median": round(ne.mean_radius_mm.median(), 2),
        "slice_thickness_mm_median": round(df.spacing_z.median(), 2),
        "flagged_cases": int((df["qc_flags"] != "").sum()),
    }
    pd.Series(s).to_csv(os.path.join(a.out, "summary.csv"))
    print(pd.Series(s).to_string())

    # review list for manual check in 3D Slicer: extremes + random sample
    rev = pd.concat([
        ne.nsmallest(10, "volume_mm3"), ne.nlargest(10, "volume_mm3"),
        ne.nlargest(10, "n_components"), ne.sample(min(30, len(ne)), random_state=0),
    ]).drop_duplicates("case")
    rev[["case", "volume_mm3", "n_components", "qc_flags"]].to_csv(os.path.join(a.out, "review_list.csv"), index=False)

    import matplotlib; matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    fig, ax = plt.subplots(2, 3, figsize=(14, 7))
    for a_, col, t in zip(ax.ravel(),
        ["volume_mm3", "n_components", "z_extent_mm", "mean_radius_mm", "dist_to_pancreas_mm", "spacing_z"],
        ["CBD volume (mm3)", "Connected pieces", "Length in z (mm)", "Mean radius (mm)", "Distance to pancreas (mm)", "Slice thickness (mm)"]):
        a_.hist(df[col].dropna(), bins=40); a_.set_title(t)
    plt.tight_layout(); plt.savefig(os.path.join(a.out, "distributions.png"), dpi=130)

if __name__ == "__main__":
    main()
