import pandas as pd
from sklearn.linear_model import LinearRegression
import sys
from pathlib import Path
import matplotlib.pyplot as plt
import seaborn as sns

aa_entropy_df = pd.read_csv(sys.argv[1])
aa_entropy_variant_df = pd.read_csv(sys.argv[2])
output_dir = Path(sys.argv[3])
output_dir.mkdir(parents=True, exist_ok=True) ## pathlib stuff

## need to analyze both csvs to see whether there's any correlation between strucutral annotation and entropy, with covariates of SASA and variant

required_columns = {"aa_position", "entropy_bits", "major_region", "minor_region", "rsa"}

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

def regression_rsa_entropy(df, region="major_region", reference="NTD"):
    model_df = df[
        ["aa_position", "entropy_bits", region, "rsa"]
    ].dropna(subset=["entropy_bits", region, "rsa"]).copy()
    categories = sorted(model_df[region].unique())
    if reference not in categories:
        raise ValueError(f"Reference region {reference} is absent")
    categories = [reference] + [value for value in categories if value != reference]
    model_df[region] = pd.Categorical(model_df[region], categories=categories)
    X = pd.get_dummies(model_df[[region, "rsa"]], drop_first=True, dtype=float)
    model = LinearRegression().fit(X, model_df["entropy_bits"])
    model_df["predicted_entropy"] = model.predict(X)
    model_df["residual"] = (
        model_df["entropy_bits"] - model_df["predicted_entropy"]
    )
    return model, X, model_df

# run regression on major regions
major_model, major_X, major_data = regression_rsa_entropy(
    aa_entropy_df, "major_region", reference="NTD"
)
major_coefficients = pd.Series(
    major_model.coef_, index=major_X.columns, name="coefficient"
)
major_coefficients.loc["Intercept"] = major_model.intercept_
major_coefficients.rename_axis("term").to_csv(
    output_dir / "pooled_major_regression_coefficients.csv"
)

# run regression on minor regions
minor_model, minor_X, minor_data = regression_rsa_entropy(
    aa_entropy_df, "minor_region", reference="loop"
)
minor_coefficients = pd.Series(
    minor_model.coef_, index=minor_X.columns, name="coefficient"
)
minor_coefficients.loc["Intercept"] = minor_model.intercept_
minor_coefficients.rename_axis("term").to_csv(
    output_dir / "pooled_minor_regression_coefficients.csv"
)

# save the summaries
major_summary.to_csv(output_dir / "pooled_major_regions.csv", index=False)
minor_summary.to_csv(output_dir / "pooled_minor_regions.csv", index=False)
variant_major_summary.to_csv(output_dir / "variant_major_regions.csv", index=False)
variant_minor_summary.to_csv(output_dir / "variant_minor_regions.csv", index=False)

major_data.to_csv(output_dir / "pooled_major_position_results.csv", index=False)
minor_data.to_csv(output_dir / "pooled_minor_position_results.csv", index=False)

fit_records = []
for name, model, X, data in [
    ("major", major_model, major_X, major_data),
    ("minor", minor_model, minor_X, minor_data)
]:
    fit_records.append({
        "model": name,
        "positions": len(data),
        "predictors": X.shape[1],
        "training_r_squared": model.score(X, data["entropy_bits"]),
        "training_rmse_bits": (data["residual"].pow(2).mean()) ** 0.5,
        "training_mae_bits": data["residual"].abs().mean()
    })
fit_summary = pd.DataFrame(fit_records)
fit_summary.to_csv(output_dir / "pooled_model_fit.csv", index=False)

print(f"Saved quantitative analysis results to {output_dir}")

## plots to visualize the differences in regression coefficients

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


