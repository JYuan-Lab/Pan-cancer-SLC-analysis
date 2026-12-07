import pandas as pd
import numpy as np
import matplotlib.pyplot as plt
import seaborn as sns
df = pd.read_csv('./TCGA_GTex_SLC6A14.csv.gz',compression='gzip',index_col=0)
heatmap_data = df.pivot_table(
    index="_study", 
    columns="tissue_merged", 
    values="TPM", 
    aggfunc="mean", 
    fill_value=0 )
tissue_order = [
    'adipose tissue', 'muscle/soft tissue', 'lining of body cavities',
    'adrenal gland', 'pituitary', 'thymus', 'paraganglia',
    'blood', 'blood vessel', 'lymphatic tissue', 'spleen',
    'heart',
    'skin', 'breast',
    'brain', 'nerve', 'eye', 
    'head and neck region', 'lung',
    'esophagus', 'stomach', 'small intestine', 'colon/rectum',
    'liver', 'bile duct',   
    'pancreas', 'salivary gland',
    'kidney', 'bladder',
    'ovary', 'uterus', 'cervix uteri', 
    'endometrium', 'vagina', 'fallopian tube','testis', 'prostate', 
]

cols_in_data = [col for col in tissue_order if col in heatmap_data.columns]
heatmap_data = heatmap_data[cols_in_data]
plt.figure(figsize=(12, 4))
sns.heatmap(heatmap_data, cmap="Blues") 
plt.title("TPM Heatmap")
plt.ylabel("Study")
plt.xlabel("Primary Site")
plt.savefig('TCGA_GTEX_heatmap.pdf',dpi=300, bbox_inches='tight')
plt.tight_layout()
plt.show()