import pandas as pd
import numpy as np

# 1. Create a fake Gene Count Matrix (100 genes, 6 patients)
np.random.seed(42)
genes = [f"Gene_{i:03d}" for i in range(1, 101)]
samples = [f"Sample_0{i}" for i in range(1, 7)]

# Generate random count numbers
data = np.random.randint(10, 2000, size=(100, 6))
df_counts = pd.DataFrame(data, columns=samples, index=genes)

# Make a few specific genes highly dynamic on purpose for our test
df_counts.loc["Gene_005", ["Sample_04", "Sample_05", "Sample_06"]] = 5000  # Up-regulated
df_counts.loc["Gene_012", ["Sample_04", "Sample_05", "Sample_06"]] = 15    # Down-regulated

# Save Count Matrix
df_counts.to_csv("raw_counts.csv")

# 2. Create the Metadata file matching samples to conditions
metadata = {
    "Sample_ID": samples,
    "Condition": ["Control", "Control", "Control", "Disease", "Disease", "Disease"]
}
df_meta = pd.DataFrame(metadata).set_index("Sample_ID")

# Save Metadata
df_meta.to_csv("metadata.csv")
print("🎉 Success! Created 'raw_counts.csv' and 'metadata.csv' in your folder.")
