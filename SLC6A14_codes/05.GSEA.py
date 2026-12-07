import gseapy as gp
X_ext_raw = pd.read_csv('EBPlusPlusAdjustPANCAN_IlluminaHiSeq_RNASeqV2.geneExp.tsv', sep='\t', index_col=0)
X_ext_raw.index = [g.split('|')[0] for g in X_ext_raw.index]
sample_names = X_ext_raw.columns.tolist()
gene_of_interest = 'SLC6A14'
expr_gene = X_ext_raw.T[gene_of_interest]
median_expr = expr_gene.median()
group = expr_gene.apply(lambda x: 'High' if x > median_expr else 'Low')
print(group.value_counts())
high_idx = np.where(group == 'High')[0]
low_idx = np.where(group == 'Low')[0]
X = X_ext_raw.T.values  # shape: samples × genes

t_stat, p_val = ttest_ind(X[high_idx, :], X[low_idx, :], axis=0, equal_var=False)
rnk = pd.Series(t_stat, index=X_ext_raw.T.columns).sort_values(ascending=False)
from collections import defaultdict
gmt_path = "h.all.v2025.1.Hs.symbols.gmt"
def read_gmt(gmt_file):
    gene_sets = defaultdict(set)
    with open(gmt_file, 'r') as f:
        for line in f:
            parts = line.strip().split("\t")
            gene_set_name = parts[0]
            genes = parts[1:]
            gene_sets[gene_set_name].update(g.upper() for g in genes)
    return gene_sets
hallmark_sets = read_gmt(gmt_path)

for name, genes in list(hallmark_sets.items())[:5]:
    print(f"{name}: {len(genes)} genes")

gsea_result = gp.prerank(
    rnk=rnk,
    gene_sets=gmt_path,
    outdir='SLC6A14/GSEA')

from gseapy import barplot
sig = gsea_result.res2d[
    gsea_result.res2d['FDR q-val'].astype(float) < 0.05
].copy()
top10 = (
    sig[sig['NES'] > 0]
    .sort_values('NES', ascending=False)
    .head(10)
)
top10['Term'] = top10['Term'].str.replace('HALLMARK_', '', regex=False)
ax = barplot(
    top10,
    column='NES',
    figsize=(6,5),
    color='steelblue'
)
ax.set_xlabel('NES')
ax.set_ylabel('')
plt.tight_layout()
plt.savefig('GSEA_top10_NES.pdf', dpi=300, bbox_inches='tight')
plt.show()

axs = gsea_result.plot(terms='HALLMARK_MTORC1_SIGNALING')
plt.savefig("GSEA.pdf", dpi=300, bbox_inches='tight')
plt.show()