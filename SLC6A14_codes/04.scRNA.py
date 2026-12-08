import pandas as pd
import matplotlib.pyplot as plt
import seaborn as sns
df = pd.read_csv('all_cancers_SLC6A14.csv.gz',compression = 'gzip')
summary = (
    df.groupby(['tissue', 'cell_class'])
    .agg(
        mean_nonzero=('gene_count', lambda x: x[x > 0].mean() if (x > 0).any() else 0),
        prop_nonzero=('gene_count', lambda x: (x > 0).mean())
    )
    .reset_index()
)
plot = summary[~summary['cell_class'].isin(['Other'])].reset_index(drop=True)
from statannotations.Annotator import Annotator
median_order = (
    plot.groupby("cell_class")["prop_nonzero"]
    .mean()
    .sort_values(ascending=False)
    .index
)

tissues = plot['tissue'].unique()
palette = sns.color_palette("tab20", n_colors=min(20, len(tissues))) 
if len(tissues) > 20:
    extra_colors = sns.color_palette("Set3", n_colors=len(tissues)-20)
    palette = palette + extra_colors
color_map = dict(zip(tissues, palette))

plt.figure(figsize=(14, 6))
sns.boxplot(
    data=plot,
    x="cell_class",
    y="prop_nonzero",
    color="white",
    fliersize=0, 
    linewidth=1,
    order=median_order
)

sns.stripplot(
    data=plot,
    x="cell_class",
    y="prop_nonzero",
    hue="tissue",
    dodge=True,
    size=6,
    alpha=0.7,
    order=median_order,
    palette=color_map
)
ax = plt.gca()
pairs = [("Epithelial", "Neural"),("Epithelial", "B"),("T", "NK")]
annotator = Annotator(ax, pairs, data=plot, x="cell_class", y="prop_nonzero")
annotator.configure(test='t-test_ind', text_format='star', loc='outside',text_offset=0.2)
annotator.apply_and_annotate()

plt.xticks(rotation=45, ha='right')
plt.xlabel("Cell Class", fontsize=12)
plt.ylabel("Proportion of Non-zero Expression", fontsize=12)
plt.title("Distribution of Expression Proportion across Cell Classes and Tissues", fontsize=14)
plt.legend(bbox_to_anchor=(1.05, 1), loc='upper left', title="Tissue", ncol=1)

plt.tight_layout()
plt.savefig("./scRNA/boxplot_prop_nonzero.pdf", dpi=300,bbox_inches="tight")
plt.show()