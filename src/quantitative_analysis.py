import pandas as pd
import sys
from pathlib import Path
import matplotlib.pyplot as plt
import seaborn as sns
from sklearn.linear_model import LinearRegression

aa_entropy_df = pd.read_csv(sys.argv[1])
aa_entropy_variant_df = pd.read_csv(sys.argv[2])
output_dir = Path(sys.argv[3])
output_dir.mkdir(parents=True, exist_ok=True) ## pathlib stuff

## need to analyze both csvs to see whether there's any correlation between strucutral annotation and entropy, with covariates of SASA and variant

# required_columns is not used in the code anymore, but it was used to check that the input dataframes had the required columns. The code was removed because it was redundant with the checks in the main script.
# required_columns = {"aa_position", "entropy_bits", "major_region", "minor_region", "rsa"}

def summarize_regions(df, region_column, by_variant = False):
    group_columns = [region_column]
    if by_variant == True:
        group_columns = ["variant", region_column]
    summary = df.groupby(group_columns).agg(
        positions = ("entropy_bits", "count"),
        mean_entropy=("entropy_bits","mean"),
        median_entropy=("entropy_bits","median"),
        std_entropy=("entropy_bits","std")
    )
    return summary.reset_index() # had to add the .reset_index() to 

# run functions and get results into the results/ directory

major_summary = summarize_regions(aa_entropy_df, "major_region")
minor_summary = summarize_regions(aa_entropy_df, "minor_region")

variant_major_summary = summarize_regions(
    aa_entropy_variant_df, "major_region", by_variant=True
)

variant_minor_summary = summarize_regions(
    aa_entropy_variant_df, "minor_region", by_variant=True
)

# save the summaries
major_summary.to_csv(output_dir / "pooled_major_regions.csv", index=False)
minor_summary.to_csv(output_dir / "pooled_minor_regions.csv", index=False)
variant_major_summary.to_csv(output_dir / "variant_major_regions.csv", index=False)
variant_minor_summary.to_csv(output_dir / "variant_minor_regions.csv", index=False)

def plot_region_entropy(df, region_column, output_file):
    plot_df = df.dropna(subset=[region_column, "entropy_bits"]).copy()
    region_order = plot_df[region_column].drop_duplicates().tolist()
    fig, ax = plt.subplots(figsize=(12, 5))
    sns.boxplot(
        data=plot_df, x=region_column, y="entropy_bits",
        order=region_order, color="lightgray",
        showfliers=False, ax=ax
    )
    sns.stripplot(
        data=plot_df, x=region_column, y="entropy_bits",
        order=region_order, color="black",
        size=3, alpha=0.5, jitter=0.15, ax=ax
    )
    ax.set_xlabel(region_column.replace("_", " ").title())
    ax.set_ylabel("Entropy (bits)")
    ax.set_title("Pooled positional entropy by structural region")
    ax.tick_params(axis="x", labelrotation=45)
    fig.tight_layout()
    fig.savefig(output_file, dpi=150)
    plt.close(fig)

plot_region_entropy(
    aa_entropy_df.sort_values("aa_position"),
    "major_region", output_dir / "pooled_major_entropy_distribution.png"
)
plot_region_entropy(
    aa_entropy_df.sort_values("aa_position"),
    "minor_region", output_dir / "pooled_minor_entropy_distribution.png"
)


def plot_variant_region_heatmap(
    summary_df, region_column, output_file, region_order=None, vmax=None
):
    matrix = summary_df.pivot(
        index="variant",
        columns=region_column,
        values="mean_entropy"
    )

    if region_order is not None:
        matrix = matrix.reindex(columns=region_order)

    matrix = matrix.sort_index()
    if matrix.empty:
        raise ValueError("No variants available for the heatmap.")

    cmap = plt.get_cmap("viridis").copy()
    cmap.set_bad("lightgray")

    fig, ax = plt.subplots(
        figsize=(max(6, len(matrix.columns) * 0.7),
                 max(3, len(matrix.index) * 0.3))
    )
    ax.set_facecolor("lightgray")

    sns.heatmap(
        matrix,
        mask=matrix.isna(),
        cmap=cmap,
        vmin=0,
        vmax=vmax,
        annot=True,
        fmt=".2f",
        annot_kws={"fontsize": 7},
        linewidths=0.4,
        cbar_kws={"label": "Mean positional entropy (bits)"},
        ax=ax
    )

    ax.set_xlabel("Structural region")
    ax.set_ylabel("Variant")
    ax.set_title("Regional entropy by HIV-1 variant")
    fig.tight_layout()
    fig.savefig(output_file, dpi=200, bbox_inches="tight")
    plt.close(fig)


shared_max = max(
    variant_major_summary["mean_entropy"].max(),
    variant_minor_summary["mean_entropy"].max()
)

plot_variant_region_heatmap(
    variant_major_summary,
    "major_region",
    output_dir / "variant_major_region_heatmap.png",
    region_order=["NTD", "IDR", "CTD"],
    vmax=shared_max
)

minor_order = (
    aa_entropy_df.sort_values("aa_position")["minor_region"]
    .dropna().drop_duplicates().tolist()
)

plot_variant_region_heatmap(
    variant_minor_summary,
    "minor_region",
    output_dir / "variant_minor_region_heatmap.png",
    region_order=minor_order,
    vmax=shared_max
)

def prepare_rsa_models(df, region_column):
    model_df = df[
        ["aa_position", "entropy_bits", region_column, "rsa"]
    ].dropna(subset=["entropy_bits", region_column, "rsa"]).copy()
    region_X = pd.get_dummies(model_df[region_column], drop_first=True, dtype=float)
    designs = {
        "region_only": region_X,
        "rsa_only": model_df[["rsa"]],
        "region_and_rsa": pd.concat([region_X, model_df[["rsa"]]], axis=1)}
    return model_df, designs

def fit_rsa_models(df, region_column, output_dir):
    model_df, designs = prepare_rsa_models(df, region_column)
    fit_records = []
    for name, X in designs.items():
        model = LinearRegression().fit(X, model_df["entropy_bits"])
        predictions = model.predict(X)
        residuals = model_df["entropy_bits"] - predictions
        coefficients = pd.Series(model.coef_, index=X.columns, name="coefficient")
        coefficients.loc["Intercept"] = model.intercept_
        coefficients.rename_axis("term").to_csv(output_dir / f"{region_column}_{name}_coefficients.csv")
        fit_records.append({
            "model": name,
            "positions": len(model_df),
            "predictors": X.shape[1],
            "training_r_squared": model.score(X, model_df["entropy_bits"]),
            "training_rmse_bits": residuals.pow(2).mean() ** 0.5
        })
    return pd.DataFrame(fit_records)

major_fit = fit_rsa_models(aa_entropy_df, "major_region", output_dir)
minor_fit = fit_rsa_models(aa_entropy_df, "minor_region", output_dir)

major_fit.to_csv(output_dir / "major_region_rsa_model_comparison.csv", index=False)
minor_fit.to_csv(output_dir / "minor_region_rsa_model_comparison.csv", index=False)