import pandas as pd
IHC = pd.read_csv('normal_ihc_data.tsv',sep="\t")
SLC6A14_IHC = IHC[IHC['Gene name']=='SLC6A14']
level_counts = pd.crosstab(
    index=SLC6A14_IHC['Tissue'], 
    columns=SLC6A14_IHC['Level']
)
level_map = {
    'Not detected': 0,
    'Low': 1,
    'Medium': 2,
    'High': 3
}
SLC6A14_IHC['Level_num'] = SLC6A14_IHC['Level'].map(level_map).astype(int) 

tissue_map = {
    'Caudate': 'Brain',
    'Cerebellum': 'Brain',
    'Cerebral cortex': 'Brain',
    'Hippocampus': 'Brain',
    'Heart muscle': 'Muscle',
    'Smooth muscle': 'Muscle',
    'Skeletal muscle': 'Muscle',
    'Bone marrow': 'Immune system',
    'Lymph node': 'Immune system',
    'Spleen': 'Immune system',
    'Tonsil': 'Immune system',
    'Bronchus': 'Respiratory tract',
    'Lung': 'Respiratory tract',
    'Nasopharynx': 'Respiratory tract',
    'Esophagus': 'Digestive system',
    'Stomach': 'Digestive system',
    'Duodenum': 'Digestive system',
    'Colon': 'Digestive system',
    'Rectum': 'Digestive system',
    'Small intestine': 'Digestive system',
    'Appendix': 'Digestive system',
    'Liver': 'Digestive system',
    'Gallbladder': 'Digestive system',
    'Pancreas': 'Digestive system',
    'Salivary gland': 'Digestive system',
    'Prostate': 'Reproductive system',
    'Seminal vesicle': 'Reproductive system',
    'Testis': 'Reproductive system',
    'Epididymis': 'Reproductive system',
    'Ovary': 'Reproductive system',
    'Endometrium': 'Reproductive system',
    'Cervix': 'Reproductive system',
    'Vagina': 'Reproductive system',
    'Fallopian tube': 'Reproductive system',
    'Placenta': 'Reproductive system',
    'Kidney': 'Urinary system',
    'Urinary bladder': 'Urinary system',
    'Adrenal gland': 'Endocrine system',
    'Thyroid gland': 'Endocrine system',
    'Parathyroid gland': 'Endocrine system',
    'Skin': 'Integumentary/connective tissue',
    'Soft tissue': 'Integumentary/connective tissue',
    'Adipose tissue': 'Integumentary/connective tissue',
    'Breast': 'Breast'
}
SLC6A14_IHC['merged_tissue'] = SLC6A14_IHC['Tissue'].map(tissue_map)
def weighted_score(x):
    positive_mask = x > 0
    positive = positive_mask.mean()
    mean_level_pos = x[positive_mask].mean() if positive > 0 else 0

    n = len(x)
    weight = min(1, n / 2)
    return positive * mean_level_pos * weight

level_counts = SLC6A14_IHC.pivot_table(
    index='merged_tissue',
    columns='cell_superclass',
    values='Level_num',
    aggfunc=weighted_score,
    fill_value=0
)
anatomical_order = [
    'Brain',                      
    'Respiratory tract',           
    'Immune system',               
    'Digestive system',            
    'Endocrine system',            
    'Urinary system',              
    'Muscle',                      
    'Integumentary/connective tissue',  
    'Reproductive system',         
    'Breast'                       
]

level_counts = level_counts.reindex(anatomical_order)

from matplotlib.colors import LinearSegmentedColormap, Normalize
level_counts = level_counts.loc[:, (level_counts != 0).any(axis=0)]
level_counts = level_counts.loc[(level_counts != 0).any(axis=1), :]
max_val = level_counts.max().max()
colors = ["#F5F5F5", "#8dd3c7", "#ffffb3"] 
cmap = LinearSegmentedColormap.from_list("custom_cmap", colors, N=256)
class CustomNormalize(Normalize):
    def __call__(self, value, clip=None):
        result = np.ma.masked_array(np.zeros_like(value, dtype=float))
        mask = value > 0
        if np.any(mask):
            result[mask] = (value[mask] - 1e-6) / max_val
        return result

norm = CustomNormalize(vmin=0, vmax=max_val)
plt.figure(figsize=(12, 6))
sns.heatmap(
    level_counts.T,
    cmap=cmap,
    norm=norm,
    linewidths=0.5,
    cbar_kws={'label': 'Average IHC Level'}
)
plt.yticks(rotation=0) 
plt.tight_layout()
plt.savefig("IHC_heatmap.pdf", dpi=300, bbox_inches="tight")
plt.show()