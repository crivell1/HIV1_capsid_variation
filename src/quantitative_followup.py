import sys
from pathlib import Path

import matplotlib
matplotlib.use("Agg")  # Save figures without opening a window.
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import seaborn as sns
from sklearn.linear_model import LinearRegression
from scipy.stats import spearmanr

## This script was laid out by HopGPT. The linear regression work with matplotlib and seaborn was a lot of documentation coordination. Code was written out and verified by CAR.

def summarize_regions(df, region, by_variant=False):
    groups = [region]
    if by_variant:
        groups = ["variant", region]
    summary = df.groupby(groups)["entropy_bits"].agg(
        positions="count", mean_entropy="mean",
        median_entropy="median", std_entropy="std"
    )
    return summary.reset_index()


## Seaborn heatmap work was aided by HopGPT
def plot_heatmap(summary, region, region_order, sizes, output_file, title, color_max):
    heatmap = summary.pivot(index="variant", columns=region, values="mean_entropy")
    heatmap = heatmap.reindex(columns=region_order).sort_index()
    labels = [f"{variant} (n={int(sizes[variant])})" for variant in heatmap.index]
    fig, ax = plt.subplots(figsize=(max(7, len(region_order) * .65),
                                    max(3, len(heatmap) * .28)))
    ax.set_facecolor("lightgray")  # Missing data appear gray, rather than as zero.
    sns.heatmap(heatmap, cmap="viridis", vmin=0, vmax=color_max,
                annot=True, fmt=".2f", annot_kws={"fontsize": 7},
                yticklabels=labels, ax=ax,
                cbar_kws={"label": "Mean positional entropy (bits)"})
    ax.set(xlabel="Structural region", ylabel="Variant", title=title)
    fig.tight_layout()
    fig.savefig(output_file, dpi=180, bbox_inches="tight")
    plt.close(fig)


def plot_rsa_entropy_by_region(pooled_df, output_dir, region_column="major_region"):
    # Each point is one pooled-data residue, not a variant or sequence.
    if region_column == "major_region":
        regions = ["NTD", "IDR", "CTD"]
        figure_name = "pooled_rsa_entropy_by_region.png"
        table_name = "pooled_region_spearman.csv"
    else:
        # Keep minor regions in their first-appearance order along p24.
        regions = pooled_df.sort_values("aa_position")[region_column].dropna().unique().tolist()
        figure_name = "pooled_rsa_entropy_by_minor_region.png"
        table_name = "pooled_minor_region_spearman.csv"
    columns = 3
    rows = int(np.ceil(len(regions) / columns))
    fig, axes = plt.subplots(rows, columns, figsize=(12, 4 * rows),
                             sharex=True, sharey=True, squeeze=False)
    axes = axes.flatten()
    results = []

    for ax, region in zip(axes, regions):
        region_df = pooled_df.loc[pooled_df[region_column] == region]
        paired_df = region_df[["rsa", "entropy_bits"]].dropna()
        paired_df = paired_df.loc[np.isfinite(paired_df).all(axis=1)]
        positions = len(paired_df)

        # A correlation is undefined if either measurement is constant.
        rho = np.nan
        status = "ok"
        if positions < 3:
            status = "too few paired residues"
        elif paired_df["rsa"].nunique() < 2 or paired_df["entropy_bits"].nunique() < 2:
            status = "constant measurement"
        else:
            rho = spearmanr(paired_df["rsa"], paired_df["entropy_bits"]).statistic

        results.append({
            region_column: region,
            "paired_residues": positions,
            "excluded_residues": len(region_df) - positions,
            "spearman_rho": rho,
            "status": status
        })
        ax.scatter(paired_df["rsa"], paired_df["entropy_bits"],
                   color="steelblue", alpha=0.65, s=22)
        rho_label = f"{rho:.2f}" if pd.notna(rho) else "undefined"
        ax.set_title(f"{region}: n={positions}, Spearman rho={rho_label}")
        ax.set_xlabel("Relative solvent accessibility (RSA)")
        ax.set_ylabel("Entropy (bits)")

    for ax in axes[len(regions):]:
        ax.set_visible(False)
    fig.tight_layout()
    fig.savefig(output_dir / figure_name, dpi=180)
    plt.close(fig)

    # Descriptive correlations only: no independence-based p-values reported.
    results = pd.DataFrame(results)
    results.to_csv(output_dir / table_name, index=False)
    return results


def compare_rsa_models(pooled_df, output_dir):
    # All models use exactly the same positions, including both annotation schemes.
    data = pooled_df.dropna(subset=["entropy_bits", "rsa", "major_region", "minor_region"])
    data.to_csv(output_dir / "pooled_model_positions.csv", index=False)
    excluded = pooled_df.loc[~pooled_df["aa_position"].isin(data["aa_position"])]
    excluded.to_csv(output_dir / "excluded_model_positions.csv", index=False)
    results = []
    for region in ["major_region", "minor_region"]:
        # Alphabetical first category is omitted: CTD for major, B-hairpin for minor.
        reference = sorted(data[region].unique())[0]
        region_predictors = pd.get_dummies(data[region], drop_first=True, dtype=float)
        predictors = {
            "region_only": region_predictors,
            "rsa_only": data[["rsa"]],
            "region_and_rsa": pd.concat([region_predictors, data[["rsa"]]], axis=1)
        }
        for name, X in predictors.items():
            model = LinearRegression().fit(X, data["entropy_bits"])
            residuals = data["entropy_bits"] - model.predict(X)
            coefficients = pd.Series(model.coef_, index=X.columns, name="coefficient")
            coefficients.loc["Intercept"] = model.intercept_
            coefficients.rename_axis("term").to_csv(output_dir / f"{region}_{name}_coefficients.csv")
            results.append({
                "region_scheme": region, "model": name, "reference_region": reference,
                "positions": len(data),
                "training_r_squared": model.score(X, data["entropy_bits"]),
                "training_rmse_bits": np.sqrt((residuals ** 2).mean())
            })
    results = pd.DataFrame(results)
    results.to_csv(output_dir / "pooled_model_comparisons.csv", index=False)
    fig, axes = plt.subplots(1, 2, figsize=(11, 4), sharey=True)
    improvements = []
    for ax, region in zip(axes, ["major_region", "minor_region"]):
        scores = results.loc[results["region_scheme"] == region].set_index("model")
        ax.bar(scores.index, scores["training_r_squared"], color=["skyblue", "lightgreen", "plum"])
        ax.set_title(region.replace("_", " ").title())
        ax.tick_params(axis="x", rotation=30)
        for baseline in ["region_only", "rsa_only"]:
            improvements.append({
                "region_scheme": region, "compared_with": baseline,
                "delta_training_r_squared": scores.loc["region_and_rsa", "training_r_squared"] - scores.loc[baseline, "training_r_squared"]
            })
    pd.DataFrame(improvements).to_csv(output_dir / "model_improvements.csv", index=False)
    axes[0].set_ylabel("Training R² (not held-out performance)")
    fig.tight_layout()
    fig.savefig(output_dir / "pooled_model_comparison.png", dpi=180)
    plt.close(fig)
    return results


if __name__ == "__main__":
    # Same three arguments as quantitative_analysis.py
    pooled_df = pd.read_csv(sys.argv[1])
    variant_df = pd.read_csv(sys.argv[2])
    output_dir = Path(sys.argv[3])
    output_dir.mkdir(parents=True, exist_ok=True)

    minimum_group_sizes = [10, 30]  # Main comparison and stricter sensitivity check.
    minimum_coverage = 0.8  # At least 80% of sequences have a standard amino acid.
    regions = ["major_region", "minor_region"]

    # One entropy measurement per position, or per variant and position.
    if pooled_df["aa_position"].isna().any() or pooled_df.duplicated("aa_position").any():
        raise ValueError("Pooled table has missing or duplicate residue positions.")
    if variant_df[["variant", "aa_position"]].isna().any().any() or variant_df.duplicated(["variant", "aa_position"]).any():
        raise ValueError("Variant table has missing or duplicate variant-position keys.")
    if variant_df.groupby("variant")["group_sequences"].nunique().gt(1).any():
        raise ValueError("A variant has inconsistent sequence counts.")

    sizes = variant_df.groupby("variant")["group_sequences"].first()
    sizes.rename("sequences").to_csv(output_dir / "variant_sample_sizes.csv")
    variant_df["coverage_fraction"] = variant_df["valid_sequences"] / variant_df["group_sequences"]
    variant_df[["variant", "aa_position", "valid_sequences", "group_sequences", "coverage_fraction"]].to_csv(
        output_dir / "variant_position_coverage.csv", index=False)
    variant_df.groupby("variant")["coverage_fraction"].agg(["min", "median"]).to_csv(
        output_dir / "variant_coverage.csv")

    # Use one color scale across every heatmap.
    all_summaries = {region: summarize_regions(variant_df, region, True) for region in regions}
    color_max = max(summary["mean_entropy"].max() for summary in all_summaries.values())
    if pd.isna(color_max) or color_max <= 0:
        color_max = 1
    region_orders = {region: pooled_df.sort_values("aa_position")[region].dropna().drop_duplicates().tolist()
                     for region in regions}
    for region in regions:
        summarize_regions(pooled_df, region).to_csv(output_dir / f"pooled_{region}_summary.csv", index=False)
        all_summaries[region].to_csv(output_dir / f"all_variants_{region}_summary.csv", index=False)
        plot_heatmap(all_summaries[region], region, region_orders[region], sizes,
                     output_dir / f"supplementary_all_variants_{region}.png",
                     "All variants: unfiltered descriptive comparison", color_max)

    # Compare variants only at positions with adequate coverage in EVERY selected variant.
    filtering_results = []
    for minimum_size in minimum_group_sizes:
        selected_variants = sizes.index[sizes >= minimum_size]
        selected = variant_df.loc[variant_df["variant"].isin(selected_variants)].copy()
        adequate = selected.loc[(selected["coverage_fraction"] >= minimum_coverage) & selected["entropy_bits"].notna()]
        position_counts = adequate.groupby("aa_position")["variant"].nunique()
        common_positions = position_counts.index[position_counts == len(selected_variants)]
        selected = selected.loc[selected["aa_position"].isin(common_positions)]
        filtering_results.append({"minimum_sequences": minimum_size, "variants": len(selected_variants),
                                  "common_positions": len(common_positions), "minimum_coverage": minimum_coverage})
        pd.DataFrame({"variant": selected_variants}).to_csv(output_dir / f"selected_variants_n{minimum_size}.csv", index=False)
        pd.DataFrame({"aa_position": common_positions}).to_csv(output_dir / f"common_positions_n{minimum_size}.csv", index=False)
        for region in regions:
            summary = summarize_regions(selected, region, True)
            summary.to_csv(output_dir / f"n{minimum_size}_{region}_summary.csv", index=False)
            if not summary.empty:
                plot_heatmap(summary, region, region_orders[region], sizes,
                             output_dir / f"n{minimum_size}_{region}_heatmap.png",
                             f"n ≥ {minimum_size}; {len(common_positions)} shared positions; coverage ≥ {minimum_coverage:.0%}", color_max)

    filtering_results = pd.DataFrame(filtering_results)
    filtering_results.to_csv(output_dir / "filtering_summary.csv", index=False)
    model_results = compare_rsa_models(pooled_df, output_dir)
    region_correlations = plot_rsa_entropy_by_region(pooled_df, output_dir)
    minor_correlations = plot_rsa_entropy_by_region(pooled_df, output_dir, "minor_region")

    print(f"Saved follow-up results to {output_dir}")
    print(filtering_results.to_string(index=False))
