"""Render publication figures using independently supplied, reviewed result tables."""
from plot_common import *

I = Path("full-reproduction/incoming")
B = I / "B-figures-55e97aa/full-reproduction/B"
C = I / "C-figures-5fd952d/full-reproduction/C"
AT14 = I / "B-AT14-300-result-4ef36fa/full-reproduction/B/AT14/compare-300-03e4b0f/validated"
L05 = I / "C-L05-final-bd9fabb/full-reproduction/C/L05-formal-v1"

def dots(ax, data, label, value, unit):
    for i, (name, group) in enumerate(data.groupby(label, sort=False)):
        y = group[value].dropna()
        ax.scatter(i + np.linspace(-.12, .12, len(y)), y, marker="os^Dv"[i % 5],
                   color=COLORS[i % 4], s=24)
    ax.set_xticks(range(data[label].nunique()), data[label].drop_duplicates())
    ax.axhline(0, color="0.65", lw=.7)
    ax.set_ylabel(unit)

p = read(B/"spatial/publisher_pathology_contrasts.tsv")
main = p.query("threshold == .9 and rule == 'exclusive' and scope == 'all_sections' and minimum == 20").copy()
fig, ax = figure(2.8)
for i, (field, label) in enumerate([("pooled", "Pooled spots"), ("equal", "Equal patient weights")]):
    ax.scatter(np.arange(len(main)) + (i-.5)*.16, 100*main[field], label=label,
               color=COLORS[i], marker="os"[i], s=45)
ax.set_xticks(range(len(main)), [f"{r.region}\n{r.n_patients} patients" for r in main.itertuples()])
ax.axhline(0, color="0.65", lw=.7)
ax.set_ylabel("Hypoxic 1 fraction difference (pp)")
ax.legend()
save(fig, "01-hypoxia-pathology", main)

B18 = I/"B-183mm-e8b40cc/full-reproduction/B/site-figures-9e84652/inputs"
umi = read(B18/"S08-patient-marker.tsv").query("patient == 'AT15' and contrast_region == 'pseudopalisade'").dropna(subset=["delta"])
fig, ax = figure(2.6)
dots(ax, umi, "gene", "delta", "Difference per 10,000 UMIs")
save(fig, "02-pseudopalisade-umi", umi)

x = read(I/"B-S11-dd618a4/S11-patient-pairs.tsv").query("panel == 315 and gene in ['HILPDA','BNIP3L','VEGFA']")
assert len(x) == 24
fig, ax = figure(2.7)
dots(ax, x, "gene", "difference", "Difference per 10,000 molecules")
save(fig, "03-xenium", x)

matches = read(L05/"author-matches.tsv")
loads = []
fig, axes = plt.subplots(2, 2, figsize=(183/25.4, 5), layout="constrained")
for i, ax in enumerate(axes.flat):
    raw = read(L05/f"axis-{i}-loadings.tsv")
    axis = matches.axis.drop_duplicates().iloc[i]
    for match in matches[matches.axis == axis].itertuples():
        u, v = raw[f"C_{match.recomputed_factor}"], raw[f"Author_Factor {match.author_factor}"]
        assert not (u.isna() ^ v.isna()).any()
        ax.scatter(v, u, s=7, color=COLORS[(match.author_factor-1)%4],
                   marker="os^Dv"[match.author_factor-1], alpha=.65)
        loads.append(pd.DataFrame(dict(axis=axis, key=raw.key, fit_factor=match.recomputed_factor,
                          author_factor=match.author_factor, fitted=u, published=v, cosine=match.cosine)))
    ax.set(title=axis, xlabel="Published loading", ylabel="Refitted loading")
save(fig, "05-gliosis-tensor", pd.concat(loads))

l = read(I/"C-communication-dd248d2/full-reproduction/C/communication-v1/L02_selected_direct_umi.tsv").query("ligand == 'SPP1' and receptor == 'CD44'")
fig, axes = figure(3.05, 2)
for i, ((source, arm), g) in enumerate(l.groupby(["source","arm"], sort=False)):
    for ax, field in zip(axes, ("umis", "positive_fraction")):
        ax.scatter(g.donor, g[field], marker="os^D"[i], color=COLORS[i],
                   label=f"{source.replace(' TAMs','')} | {arm}", s=22)
for ax, label in zip(axes, ("Observed UMIs", "Fraction of cells detected")):
    ax.set_ylabel(label)
    ax.tick_params(axis="x", rotation=55)
axes[0].legend(fontsize=8)
save(fig, "06-spp1-cd44", l)

s = read(C/"figures-v1/gbo_state_input.tsv").query("gfp == 'All' and ratio == .05 and state in ['Hypoxic', 'Gliosis-like', 'Proliferative']").dropna(subset=["delta"])
fig, ax = figure(2.65)
dots(ax, s, "state", "delta", "Radial position difference")
save(fig, "07-organoid-labels", s)

g = read(C/"gbo/G05_marker_radial_all.tsv").query("hull_ratio == .05 and umi_upper_quantile == 1 and gene in ['HILPDA','OLIG1']").dropna(subset=["rho"])
fig, ax = figure(2.6)
dots(ax, g, "gene", "rho", "Spearman correlation with radial measure")
save(fig, "08-organoid-counts", g)

h = read(AT14/"auxiliary/hypoxic.tsv").query("left == 'published' and right in ['joint-35','checkpoint-40','joint-300']").copy()
sections = sorted(h.section.unique())
models = ["joint-35", "checkpoint-40", "joint-300"]
labels = ["35, short reference", "40, same reference as 300", "300, formal reference"]
metrics = [("spearman", "Spearman correlation"), ("signed_difference", "Signed mean bias"), ("mae", "Mean absolute error")]
fig, axes = plt.subplots(2, 3, figsize=(183/25.4, 4.55), layout="constrained")
for row, (state, group) in zip(axes, h.groupby("state")):
    for ax, (field, label) in zip(row, metrics):
        for i, model in enumerate(models):
            part = group[group.right == model].set_index("section").loc[sections]
            ax.scatter(np.arange(4)+(i-1)*.15, part[field], color=COLORS[i],
                       marker="os^"[i], label=labels[i])
        if field == "signed_difference":
            ax.axhline(0, color="0.65", lw=.7)
        ax.set_xticks(range(4), [section.split("-FO-")[-1] for section in sections])
        ax.set(title=state, ylabel=label)
handles, names = axes[0,0].get_legend_handles_labels()
fig.legend(handles, names, loc="outside lower center", ncol=3, fontsize=8)
save(fig, "11-at14", h)

site = read(B18/"S04-within-patient.tsv")
fig, ax = figure(3)
ax.scatter(site.same_site_js, site.other_site_js, color=COLORS[0], s=19)
ax.plot([0,1], [0,1], color="0.65", lw=.7)
ax.set(xlabel="Same-site Jensen–Shannon distance", ylabel="Off-site Jensen–Shannon distance")
save(fig, "S02-rna-visium", site)

roi = read(C/"special/K05_roi_correlations.tsv")
long = roi.melt(id_vars=["clone","n_shared_roi"], value_vars=["OPC-NPC-like","AC-gliosis-hypoxia"], var_name="state", value_name="rho")
fig, ax = figure(2.75)
for i, (state, group) in enumerate(long.groupby("state")):
    ax.scatter(group.clone+(i-.5)*.17, group.rho, color=COLORS[i], marker="os"[i], label=state)
ax.axhline(0, color="0.65", lw=.7)
ax.set(xlabel="Inferred clone", ylabel="ROI correlation")
ax.legend()
save(fig, "S03-at3-roi", long)

cl = read("handoff/incoming/C-sealed/tables/clone_composition.tsv")
cl = cl[(cl.probability_gt == .90) & (cl.level == "coarse") & (cl.selection == "joint_seed") & cl.site.str.endswith(("FO-1","FO-2"))].copy()
assert len(cl)
cl["site_short"] = cl.site.str.split("-FO-").str[-1]
fig, axes = figure(3, 2)
for ax, (site_name, rows) in zip(axes, cl.groupby("site_short")):
    positive = rows[rows.supported].groupby("clone").size().reindex(rows.clone.unique(), fill_value=0)
    ax.bar(positive.index.astype(str), positive.values, color=COLORS[0])
    ax.set(title=f"FO-{site_name}", xlabel="Inferred clone", ylabel="Supported coarse states")
save(fig, "S04-at10-clones", cl)

t = read(C/"figures-v1/t01_unique_nuclear_site.tsv")
keys = ["patient","Patient_Clone","site_id","high_diversity_within_public_subset"]
t = t[t.state.isin(["developmental","gliosis_hypoxia"])].pivot(index=keys,columns="state",values=["n","median"]).dropna()
t.columns = [f"{metric}_{state}" for metric,state in t.columns]
t = t.reset_index()
t["delta"] = t.median_gliosis_hypoxia - t.median_developmental
assert len(t) == 90 and (t.delta > 0).sum() == 87
fig, ax = figure(2.65)
dots(ax, t, "patient", "delta", "Gliosis–hypoxia minus developmental latent time")
save(fig, "S05-pseudotime", t)

sens = p.query("scope == 'all_sections' and rule == 'exclusive'").copy()
fig, axes = figure(3, 2)
for ax, field in zip(axes, ["pooled","equal"]):
    for i, ((region, thresh), group) in enumerate(sens.groupby(["region","threshold"])):
        ax.plot(group.minimum, 100*group[field], marker="os^"[i//2],
                ls="-" if i % 2 else "--", label=f"{region} | {thresh}", color=COLORS[i//2])
    ax.axhline(0, color="0.65", lw=.7)
    ax.set(title={"pooled":"Pooled spots","equal":"Equal patient weights"}[field],
           xlabel="Minimum valid spots per region", ylabel="Hypoxic 1 difference (pp)")
axes[1].legend(fontsize=8)
save(fig, "S08-sensitivity", sens)

# Independent lead-author recount from the frozen spot-level projection.
spots = read(I/"B-site-validation-48e2252/S08-L01-spots.tsv.gz")
assert not spots.duplicated(["section","spot_id"]).any()
overlap = spots.filter(regex="^overlap_").ge(.9)
usable = overlap.sum(axis=1).eq(1) & spots.six_state_sum.gt(0) & spots.patient.eq("AT15")
source = read(B/"figures-267db5c-v1/pseudopalisade.tsv").set_index("scope")
recount = []
for scope, mask in (("all_sections", usable), ("same_section", usable & spots.section.str.endswith("S33"))):
    arm = [spots[mask & overlap[f"overlap_{key}"]] for key in ("pseudopalisade","cellular")]
    reference = source.loc[scope]
    counts = [len(frame) for frame in arm]
    assert counts == [reference.n1,reference.n2], (scope, counts)
    sums = [(frame.state_hypoxic1 / frame.six_state_sum).sum() for frame in arm]
    diff = sums[0]/counts[0] - sums[1]/counts[1]
    assert np.isclose(diff,reference.equal,rtol=1e-12,atol=1e-12)
    recount.append((scope,*counts,*sums,reference.equal,diff,100*(diff-reference.equal)))
table = pd.DataFrame(recount,columns=["scope","target_spots","reference_spots","target_fraction_sum",
                             "reference_fraction_sum","B_difference","A_recount_difference","discrepancy_pp"])
fig, ax = figure(2.5)
for i, (field,label) in enumerate([("B_difference","B result"),("A_recount_difference","A independent calculation")]):
    ax.scatter(np.arange(2)+(i-.5)*.12,100*table[field],marker="os"[i],color=COLORS[i],label=label)
ax.set_xticks(range(2), ["Across sections","Within S33"])
ax.set(ylabel="Hypoxic 1 fraction difference (pp)", ylim=(0,22))
ax.legend()
save(fig, "S06-pseudopalisade", table)
