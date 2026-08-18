import pandas as pd
import numpy as np
import scipy.stats as stats
import matplotlib.pyplot as plt
import seaborn as sns

print("🚀 Starting Bioinformatics Analysis Pipeline...")

# 1. LOAD DATA
counts = pd.read_csv("raw_counts.csv", index_col=0)
metadata = pd.read_csv("metadata.csv", index_col=0)

# 2. GROUP PATIENT SAMPLES
control_samples = metadata[metadata['Condition'] == 'Control'].index.tolist()
disease_samples = metadata[metadata['Condition'] == 'Disease'].index.tolist()

# 3. LIBRARY SIZE NORMALIZATION (CPM Transformation)
# Divide counts by column sum, multiply by 1 Million
norm_counts = counts.div(counts.sum(axis=0), axis=1) * 1_000_000

# 4. ROW-BY-ROW STATISTICAL LOOP
results = []
for gene in norm_counts.index:
    control_vals = norm_counts.loc[gene, control_samples].values
    disease_vals = norm_counts.loc[gene, disease_samples].values
    
    # Calculate group averages
    mean_control = np.mean(control_vals)
    mean_disease = np.mean(disease_vals)
    
    # Calculate Log2 Fold Change (adding 0.1 prevents mathematical division errors)
    fold_change = (mean_disease + 0.1) / (mean_control + 0.1)
    log2fc = np.log2(fold_change)
    
    # Run independent two-sample T-test
    t_stat, p_val = stats.ttest_ind(disease_vals, control_vals, equal_var=False)
    
    results.append({
        'Gene_ID': gene,
        'Log2FoldChange': log2fc,
        'P_value': p_val
    })

# Convert calculation arrays into a structured dataframe table
df_results = pd.DataFrame(results).set_index('Gene_ID')

# 5. STRICT CUTOFF FILTERING FOR SIGNIFICANT GENES (DEGs)
# Rule: P-value must be less than 0.05 and absolute Log2FC must be 1 or higher
significant_DEGs = df_results[(df_results['P_value'] < 0.05) & (df_results['Log2FoldChange'].abs() >= 1)]

# Round decimals for professional formatting and save file
significant_DEGs = significant_DEGs.round({'Log2FoldChange': 4, 'P_value': 6})
significant_DEGs.to_csv("filtered_DEGs_output.csv")
print(f"📊 Filtered out {len(significant_DEGs)} Significant Differentially Expressed Genes (DEGs). Saved to file.")

# 6. VISUALIZATION - GENERATE VOLCANO PLOT
plt.figure(figsize=(8, 6))
df_results['-log10_P'] = -np.log10(df_results['P_value'])

# Plot baseline noise genes in grey, significant markers in red
sns.scatterplot(data=df_results, x='Log2FoldChange', y='-log10_P', color='grey', alpha=0.5, label='Non-significant')
if not significant_DEGs.empty:
    sns.scatterplot(data=df_results.loc[significant_DEGs.index], x='Log2FoldChange', y='-log10_P', color='red', alpha=0.9, label='Significant DEGs')

# Add threshold cutoff lines on the graph canvas
plt.axhline(-np.log10(0.05), color='black', linestyle='--', alpha=0.7)
plt.axvline(1, color='black', linestyle='--', alpha=0.7)
plt.axvline(-1, color='black', linestyle='--', alpha=0.7)

plt.title("Gene Expression Visual Output: Volcano Plot", fontsize=14, fontweight='bold')
plt.xlabel("Log2 Fold Change", fontsize=12)
plt.ylabel("-Log10 P-value", fontsize=12)
plt.legend(loc='upper center')
plt.tight_layout()

# Save final graphical figure
plt.savefig("volcano_plot.png", dpi=300)
print("🌋 Volcano Plot successfully drawn and saved as 'volcano_plot.png'. Analysis complete!")
