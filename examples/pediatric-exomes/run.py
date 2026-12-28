"""Pediatric WES diagnostic yield. All denominators come from Table 1."""

from charts import (
    DATA,
    figure,
    finish,
    read,
    save,
    verify,
    INK,
    TEAL,
    RUST,
    BLUE,
    GRAY,
    np,
    pd,
)
from scipy.stats import fisher_exact, norm

verify()
d = read(DATA / "cohort.tsv")
assert d.subgroup.is_unique and (d.diagnosed <= d.total).all()
for group in ["Sex", "Age", "Assay"]:
    x = d[d.axis == group]
    assert x.total.sum() == 144 and x.diagnosed.sum() == 61
d.loc[len(d)] = ["All", "All children", 144, 61, 42.36]


def wilson(y, n):
    z = norm.ppf(0.975)
    p = y / n
    center = (p + z * z / (2 * n)) / (1 + z * z / n)
    radius = z * np.sqrt(p * (1 - p) / n + z * z / (4 * n * n)) / (1 + z * z / n)
    return center - radius, center + radius


d["rate"] = d.diagnosed / d.total
d["lower"], d["upper"] = wilson(d.diagnosed, d.total)
assert np.allclose(d.rate * 100, d.published_pct, atol=0.005)
save(d, "diagnostic_yield")
rows = []
for axis in ("Sex", "Age", "Assay"):
    a, b = d[d.axis == axis].itertuples(index=False)
    # Independent-proportions score interval (Newcombe hybrid).
    diff = b.rate - a.rate
    lower = diff - np.hypot(b.rate - b.lower, a.upper - a.rate)
    upper = diff + np.hypot(b.upper - b.rate, a.rate - a.lower)
    p = fisher_exact(
        [[b.diagnosed, b.total - b.diagnosed], [a.diagnosed, a.total - a.diagnosed]]
    ).pvalue
    rows.append([b.subgroup + " minus " + a.subgroup, diff, lower, upper, p])
contrast = pd.DataFrame(
    rows, columns=["contrast", "difference", "lower", "upper", "fisher_p_unadjusted"]
)
save(contrast, "contrasts")
src = "Lai et al. (2024), Table 1   /   144 children in southeastern China   •   intervals recalculated"
for symptoms in [False, True]:
    sub = d[d.axis == "Symptom"] if symptoms else d.iloc[[13, 0, 1, 2, 3, 4, 5]]
    title = (
        "Diagnostic yield by presenting feature"
        if symptoms
        else "Pediatric exome sequencing  /  diagnostic yield"
    )
    fig = figure(
        title,
        "Points show the diagnosed fraction and lines show 95% Wilson intervals. "
        + (
            "Children can appear in several rows."
            if symptoms
            else "Each split reuses the cohort."
        ),
        11,
        5.9,
    )
    ax = fig.add_axes([0.30, 0.18, 0.52, 0.6])
    for i, r in enumerate(sub.itertuples()):
        c = TEAL if r.axis != "Assay" else BLUE
        ax.plot([100 * r.lower, 100 * r.upper], [i, i], color=c, lw=2)
        ax.scatter(100 * r.rate, i, s=60, color=c, zorder=3)
        ax.text(
            1.02,
            i,
            f"{r.diagnosed:2} / {r.total:<3}    {100*r.rate:4.1f}%",
            transform=ax.get_yaxis_transform(),
            va="center",
            fontfamily="monospace",
        )
    ax.axvline(100 * 61 / 144, ls="--", color=GRAY, zorder=0)
    ax.set_yticks(range(len(sub)), sub.subgroup)
    ax.set(
        xlim=(0, 100),
        ylim=(len(sub) - 0.5, -0.5),
        xlabel="Diagnostic yield (%)   ·   dashed line = cohort rate",
    )
    finish(fig, "phenotypes" if symptoms else "yield", src)
print(contrast.to_string(index=False))
