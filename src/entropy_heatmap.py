import sys
import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
from Bio import SeqIO

df = pd.read_csv(sys.argv[1])

# taking this from entropy_viz.py and modifying it to create a heatmap of entropy by variant instead of a line plot of entropy by amino acid position
alignment_file = sys.argv[2]  # Read the mapping file

hxb2_seq = None

for record in SeqIO.parse(alignment_file, "fasta"):
    if record.id.split(".")[-1] == "K03455":
        hxb2_seq = str(record.seq)
if hxb2_seq is None:
    raise ValueError("HXB2 reference K03455 was not found.")

mapping_rows = []
aa_position =0 
for alignment_column, amino_acid in enumerate(hxb2_seq, start =1): #had to get some google help on the enumerate function to get the alignment column and amino acid
    if amino_acid != "-" and amino_acid != ".":
        aa_position += 1
        mapping_rows.append({"alignment_column": alignment_column, "aa_position": aa_position})
    else:
        mapping_rows.append({"alignment_column": alignment_column, "aa_position": None})


mapping_df = pd.DataFrame(mapping_rows, columns=["alignment_column", "aa_position"])
df = df.merge(
    mapping_df,
    on="alignment_column",
    how="left",
    validate="many_to_one"
)
df = df.dropna(subset=["aa_position"])
df["aa_position"] = df["aa_position"].astype(int)

## had to look up how to create a heatmap with matplotlib - apparently its not as straightforward as using another heatmap library like seaborn
## a bit of googling and HopGPT here to get this working correctly

letter_variants = df["variant"].str.fullmatch(
    r"(?:A[1-8]?|B|C|D|F[12]?|G|H|J|K|L|M|N|O|P|U)+",
    na=False
)
df = df.loc[letter_variants].copy()
minimum_sequences = 1
df = df.loc[df["group_sequences"] >= minimum_sequences].copy()
if df.empty:
    raise ValueError("No variants meet the label and sequence-count filters.")

heatmap = df.pivot( # have to pivot the dataframe to create a matrix suitable for a heatmap
    index="variant",
    columns="aa_position",
    values="entropy_bits"
).sort_index(axis=1)

subtype_order = [
    "A", "B", "C", "D", "F", "G", "H",
    "J", "K", "L", "M", "N", "O", "P", "U"
]
order_lookup = {subtype: position for position, subtype in enumerate(subtype_order)}
variant_order = sorted(
    heatmap.index,
    key=lambda variant: (order_lookup.get(variant[0], 999), len(variant), variant)
)
heatmap = heatmap.reindex(variant_order)


group_sizes = df.groupby("variant")["group_sequences"].first() #group each variant and get the first group size for labeling
labels = [
    f"{variant} (n={int(group_sizes[variant])})"
    for variant in heatmap.index
]

cmap = plt.get_cmap("viridis").copy() # create a copy of the colormap so I can modify the missing vals without affecting the original
cmap.set_bad("lightgray")

fig, ax = plt.subplots(
    figsize=(16, max(3, len(heatmap.index) * 0.5))
)

image = ax.imshow(
    np.ma.masked_invalid(heatmap.to_numpy()), # hiding the missing values in the heatmap
    aspect="auto",
    interpolation="nearest",
    cmap=cmap,
    vmin=0,
    vmax=np.log2(20)
)

ax.set_yticks(range(len(labels))) ## axis formatting and labeling - will have to continue messing with this to get the same graph as the paper we are recreating
ax.set_yticklabels(labels)

row_variants = heatmap.index.tolist()
for row_number in range(1, len(row_variants)):
    previous_letter = row_variants[row_number - 1][0]
    current_letter = row_variants[row_number][0]
    if current_letter != previous_letter:
        ax.axhline(
            y=row_number - 0.5,
            color="white",
            linewidth=2
        )

ticks = np.arange(0, len(heatmap.columns), 20)
ax.set_xticks(ticks)
ax.set_xticklabels(heatmap.columns[ticks])

ax.set_xlabel("HXB2 p24 Amino Acid Position")
ax.set_ylabel("Variant")
ax.set_title("Shannon entropy by HIV-1 variant")
fig.colorbar(image, ax=ax, label="Entropy (bits)")

fig.tight_layout()
fig.savefig(sys.argv[3], dpi=150)
plt.show() #uncomment this line if you want to display the plot interactively
plt.close()


### Making a condensed version of the heatmap to be a little more reader friendly
## Will contain less variant groups (similar to Troyano-Hernaez et al)

def plot_group_entropy_heatmap(frequency_file, mapping_df, output_file):
    from pathlib import Path

    frequencies = pd.read_csv(frequency_file)

    # Label-based grouping. Unresolved labels stay unassigned.
    labels = frequencies["variant"].fillna("").astype(str)
    frequencies["group"] = pd.NA

    for group in ["N", "O", "P"]:
        frequencies.loc[labels.eq(group), "group"] = group

    # Recognized group-M subtype combinations and conventional CRF labels.
    m_subtypes = labels.str.fullmatch(
        r"(?:A[1-8]?|B|C|D|F[12]?|G|H|J|K|L)+",
        na=False
    )
    m_crfs = labels.str.fullmatch(
        r"\d+_(?:[A-Za-z0-9]+)",
        na=False
    )
    frequencies.loc[m_subtypes | m_crfs | labels.eq("M"), "group"] = "M"

    # Report labels that cannot be confidently assigned by these rules.
    unresolved = frequencies.loc[
        frequencies["group"].isna(), "variant"
    ].drop_duplicates()
    print("Labels excluded from M/N/O/P:", unresolved.tolist())

    # The pooled sample includes all labels, including unresolved ones.
    pooled = frequencies.copy()
    pooled["group"] = "HIV-1 pooled sample"
    grouped = frequencies.dropna(subset=["group"]).copy()
    combined = pd.concat([pooled, grouped], ignore_index=True)

    # Sum counts, not entropy values or percentages.
    counts = combined.groupby(
        ["group", "alignment_column", "amino_acid"],
        dropna=False
    )["count"].sum().reset_index()

    totals = counts.groupby(
        ["group", "alignment_column"]
    )["count"].transform("sum")

    counts["entropy_term"] = np.nan
    valid = (counts["count"] > 0) & (totals > 0)
    probabilities = counts.loc[valid, "count"] / totals.loc[valid]
    counts.loc[valid, "entropy_term"] = (
        -probabilities * np.log2(probabilities)
    )

    entropy = counts.groupby(
        ["group", "alignment_column"]
    )["entropy_term"].sum(min_count=1).reset_index()
    entropy = entropy.rename(columns={"entropy_term": "entropy_bits"})

    entropy = entropy.merge(
        mapping_df, on="alignment_column",
        how="left", validate="many_to_one"
    ).dropna(subset=["aa_position"])
    entropy["aa_position"] = entropy["aa_position"].astype(int)

    order = ["HIV-1 pooled sample", "M", "N", "O", "P"]
    heatmap = entropy.pivot(
        index="group", columns="aa_position", values="entropy_bits"
    ).reindex(order).sort_index(axis=1)

    # Count each original variant once, rather than once per CSV row.
    sizes = combined[
        ["group", "variant", "group_sequences"]
    ].drop_duplicates().groupby("group")["group_sequences"].sum()
    row_labels = [
        f"{group} (n={int(sizes.get(group, 0))})" for group in order
    ]

    cmap = plt.get_cmap("viridis").copy()
    cmap.set_bad("lightgray")
    fig, ax = plt.subplots(figsize=(14, 3.5))
    image = ax.imshow(
        np.ma.masked_invalid(heatmap.to_numpy(dtype=float)),
        aspect="auto", interpolation="nearest",
        cmap=cmap, vmin=0, vmax=np.log2(20)
    )
    ax.set_yticks(range(len(order)))
    ax.set_yticklabels(row_labels)
    ticks = np.arange(0, len(heatmap.columns), 20)
    ax.set_xticks(ticks)
    ax.set_xticklabels(heatmap.columns[ticks])
    ax.set_xlabel("HXB2 p24 amino-acid position")
    ax.set_title("Pooled and group-specific p24 entropy")
    fig.colorbar(image, ax=ax, label="Entropy (bits)")

    output_path = Path(output_file)
    condensed_path = output_path.with_name(
        output_path.stem + "_condensed.png"
    )
    entropy.to_csv(condensed_path.with_suffix(".csv"), index=False)
    fig.tight_layout()
    fig.savefig(condensed_path, dpi=300)
    plt.close(fig)


plot_group_entropy_heatmap(
    sys.argv[4], mapping_df, sys.argv[3]
)

