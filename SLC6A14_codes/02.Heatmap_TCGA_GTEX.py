import pandas as pd
import numpy as np
import matplotlib.pyplot as plt
import seaborn as sns
df = pd.read_csv('./TCGA_GTex_SLC6A14.csv.gz',compression='gzip',index_col=0)
heatmap_data = df.pivot_table(
    index="_study", 
    columns="tissue_merged", 
    values="TPM", 
    aggfunc="mean")
tissue_order = ['adrenal gland', 'skin', 'breast', 'brain', 'lung', 'esophagus', 'stomach', 'colon', 
    'liver', 'pancreas', 'kidney', 'bladder', 'ovary', 'uterus', 'testis', 'prostate', 'soft tissue,bone', 
    'lining of body cavities', 'thyroid gland', 'thymus', 'paraganglia', 'lymphatic tissue', 'eye', 
    'head and neck region', 'rectum', 'bile duct', 'cervix', 'endometrium', 'adipose tissue', 'muscle', 
    'pituitary', 'thyroid', 'blood', 'blood vessel', 'spleen', 'heart', 'nerve', 'small intestine',
    'salivary gland', 'cervix uteri', 'vagina', 'fallopian tube']

cols_in_data = [
    col for col in tissue_order
    if col in heatmap_data.columns
]
heatmap_data = heatmap_data.reindex(columns=cols_in_data)

cmap = plt.get_cmap("Blues").copy()
cmap.set_bad("#F0F2F5")

plt.figure(figsize=(14, 4))

sns.heatmap(
    heatmap_data,
    cmap=cmap,
    mask=heatmap_data.isna(),
    linewidths=1,
    linecolor="white"
)

plt.title("TPM Heatmap")
plt.ylabel("Study")
plt.xlabel("Primary Site")
plt.tight_layout()
plt.savefig('TCGA_GTEX_heatmap.pdf',dpi=300, bbox_inches='tight')
plt.show()