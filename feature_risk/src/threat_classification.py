#!/usr/bin/env python3
"""
# MAIN PIPELINE EXECUTION
# ==============================================================================
# Stage 1: Load organism-specific threat classification rules
# Stage 2: Load ABRicate virulence and AMR summary matrices
# Stage 3: Integrate genome metadata with resistance and virulence profiles
# Stage 4: Identify high-risk virulence genes, last-resort AMR genes,
#     and multidrug-resistant (MDR) genomes
# Stage 5: Assign threat categories using configuration-driven rules
# Stage 6: Export final genome threat classification registry
# Stage 7: Generate threat category distribution visualizations
# ==============================================================================
"""

import os
import argparse
import json
import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
import seaborn as sns
from scipy.stats import kruskal
from matplotlib.lines import Line2D
from matplotlib.colors import ListedColormap
from matplotlib import colormaps
from matplotlib.patches import Patch


###############################################################################
# ARGUMENTS
###############################################################################

def parse_arguments():
    parser = argparse.ArgumentParser(description="Genomes Threat Classification Matrix")

    parser.add_argument("--organism", required=True, help="Organism Name")
    parser.add_argument("--virulence", required=True, help="Path to ABRicate VFDB summary")
    parser.add_argument("--amr", required=True, help="Path to ABRicate ResFinder summary")
    parser.add_argument("--plasmid", required=True, help="Path to ABRicate PlasmidFinder summary")
    parser.add_argument("--config", required=True, help="Path to evaluation rules config JSON profile")
    parser.add_argument("--outdir", required=True, help="Target folder directory for outputs")

    return parser.parse_args()

###############################################################################
# CONFIG
###############################################################################

def load_config(config_file, organism):

    with open(config_file) as fh:
        config = json.load(fh)

    if organism not in config["organisms"]:
        raise ValueError(f"Organism '{organism}' not found in config")

    print(config["organisms"][organism])

    return config["organisms"][organism], config


def get_matching_columns(df, gene_list):
    """
    IDENTIFY TARGET GENE COLUMNS
    Purpose
    Identify DataFrame columns corresponding to user-defined target genes.
    This function performs a case-insensitive search across ABRicate summary
    matrix headers and returns all columns matching the configured gene names.

    Parameters
    df : pandas.DataFrame (Combined ABRicate summary matrix.0
    gene_list : list (Target gene names defined in the configuration file.)
    Returns
    list - Unique list of matching DataFrame column names.
    """
    # Create a quick lowercase lookup map of original column headers to minimize casing mismatches
    lower_cols = {col.lower(): col for col in df.columns}
    matched_cols = []
    
    # Track matching columns per query gene target
    for gene in gene_list:
        gene_lower = gene.lower()
        # Extract matching DataFrame column names containing the gene substring
        matched_cols.extend([orig for low, orig in lower_cols.items() if gene_lower in low])
        
    return list(set(matched_cols))


def classify_genomes(virulence_path, amr_path, organism_config, organism_name):
    """
    GENOME THREAT CLASSIFICATION ENGINE

    Purpose
    Classify bacterial genomes into threat categories by integrating:
        • Virulence gene profiles
        • Antimicrobial resistance profiles
        • Organism-specific classification rules

    Classification Categories
    Category 3 : Super Hybrid (High-risk virulence genes + last-resort AMR genes)
    Category 2 : High Risk
        High-risk virulence genes OR
        last-resort AMR genes OR
        multidrug resistance profile
    Category 1 : Typical Pathogen (Moderate-risk virulence genes)
    Category 0 : Baseline ( No significant virulence or resistance signatures detected)

    Workflow
    1. Load virulence and AMR summary matrices
    2. Merge ABRicate outputs
    3. Load organism-specific rules
    4. Detect virulence and AMR signatures
    5. Calculate MDR status
    6. Assign threat categories
    7. Export final classification registry

    Parameters
    virulence_path : str (VFDB summary matrix.)
    amr_path : str (ResFinder summary matrix.)
    threat_classification_path : str (Output file name.)
    config : dict (Organism-specific classification rules.)

    Returns
    Final threat classification table.
    """
    try:
        print("Starting genome threat classification...")
        
        # ------------------------------------------------------------------
        # # STEP 1: LOAD ABRICATE SUMMARY MATRICES
        # ------------------------------------------------------------------
        vir_df = pd.read_csv(virulence_path, sep='\t')
        amr_df = pd.read_csv(amr_path, sep='\t')
        print(f"Loaded virulence data ({len(vir_df)} rows) and AMR data ({len(amr_df)} rows).")
        
        # Merge ABRicate summaries on file keys; swap null alignments for standard '.' placeholders
        df = pd.merge(vir_df, amr_df, on='#FILE', how='left').fillna('.')
    
        # Strip path extensions from file headers to obtain uniform assembly accessions
        df["#FILE"] = df["#FILE"].apply(lambda x: os.path.basename(str(x)).replace(".fna", ""))
        df = df.copy()
        df["organism"] = organism_name

        # ==========================================================================
        # STEP 2: LOAD ORGANISM-SPECIFIC CLASSIFICATION RULES
        # Extract virulence, AMR, MDR threshold, and category definitions
        # from the configuration profile.
        # ==========================================================================

        categories = organism_config["categories"]
        mdr_threshold = organism_config["mdr_threshold"]

        hr_cols = get_matching_columns(df, 
                            organism_config["virulence_genes"]["high_risk"])
        
        mr_cols = get_matching_columns(df,
                            organism_config["virulence_genes"]["moderate_risk"])
        
        lr_cols = get_matching_columns(df,
                            organism_config["amr_genes"]["last_resort"])
        
        c_amr_cols = get_matching_columns(df,
                            organism_config["amr_genes"]["common_amr"])
        
        # ==========================================================================
        # STEP 3: DETECT VIRULENCE AND AMR SIGNATURES
        # Create vectorized presence/absence profiles for target
        # virulence and antimicrobial resistance determinants.
        # ==========================================================================
        # Creates binary columns indicating whether a row contains true genes (any data cell not equal to '.')
        has_hr = (df[hr_cols] != '.').any(axis=1) if hr_cols else pd.Series(False, index=df.index)
        has_mr = (df[mr_cols] != '.').any(axis=1) if mr_cols else pd.Series(False, index=df.index)
        has_lr = (df[lr_cols] != '.').any(axis=1) if lr_cols else pd.Series(False, index=df.index)
        
        # Vectorized MDR Calculation: Sum across rows to determine how many common AMR genes are active
        common_amr_count = (df[c_amr_cols] != '.').sum(axis=1) if c_amr_cols else pd.Series(0, index=df.index)
        is_mdr = common_amr_count >= mdr_threshold
        has_common_amr = common_amr_count > 0
        # ==========================================================================
        # STEP 4: ASSIGN THREAT CATEGORIES
        # Apply organism-specific threat classification rules to generate
        # final threat labels and numerical category scores.
        # ==========================================================================
        conditions = [
            (has_hr & has_lr),                 # Category 3: Super Hybrid (Both High Virulence + Last Resort Resistance)
            (has_hr | has_lr | (has_mr & is_mdr)),        # Category 2: High Risk (Any High Virulence, Last Resort, or MDR profile)
            (has_mr)       #(has_mr & has_common_amr)|(has_mr) # Category 1: Typical Pathogen (Moderate risk genes present)
        ]
        
        level_choices = ["super_hybrid", "high_risk", "typical_pathogen"]
        score_choices = [categories["super_hybrid"]["score"], categories["high_risk"]["score"], categories["typical_pathogen"]["score"]]
        
        # Assign risk labels globally; unassigned rows fall back to 'baseline' (Category 0)
        df["Threat_Level"] = np.select(conditions, level_choices, default="baseline")
        df["Threat_Category"] = np.select(conditions, score_choices, default=categories["baseline"]["score"])
        
        # Re-index critical risk assessment tracking headers to the front of the data table
        cols = df.columns.tolist()
        cols.insert(1, cols.pop(cols.index('Threat_Level')))
        cols.insert(2, cols.pop(cols.index('Threat_Category')))
        cols.insert(3, cols.pop(cols.index('organism')))
        df = df[cols]

        if df.empty:
            raise ValueError("Threat classification produced an empty dataframe.")

        # df.to_csv(threat_classification_path, index=False)
         
        print(f"Analysis complete.")
        return df
        
    except Exception as e:
        print(f"Threat classification failed: {str(e)}")
        raise


def visualize_threat_distribution(plot_df, output_folder_path):
    """
    GENERATE THREAT DISTRIBUTION VISUALIZATIONS

    Purpose
    Create publication-ready visualizations summarizing genome threat classification results.

    Generated Outputs
    1. Threat category bar chart
    2. Threat category pie chart

    Parameters
    plot_df : pandas.DataFrame (Threat classification results.)
    output_folder_path : str (Output directory for generated figures.)
    """
    try:
        print("Starting fast visualization of Threat Categories...")
        
        # Activate the optimization preset to skip expensive line-smoothing loops
        plt.style.use('fast')
        
        # Vectorized profile count compilation (microsecond execution)
        threat_order = ["baseline", "typical_pathogen", "high_risk", "super_hybrid"]
        category_counts = plot_df['Threat_Level'].value_counts().reindex(threat_order, fill_value=0)
        
        category_labels = ["Baseline Risk", "Typical Pathogen", "High-Risk", "Super-Hybrid"]
        colors = ['#2ca02c', '#ff7f0e', '#d62728', '#9467bd']
        counts = category_counts.values
        
        # ==========================================================================
        # FIGURE 1: THREAT CATEGORY BAR CHART
        # Visualize the number of genomes assigned to each threat level.
        # ==========================================================================
        fig, ax = plt.subplots(figsize=(10, 6))
        bars = ax.bar(category_labels, counts, color=colors, edgecolor='black', linewidth=1.5)
        
        # Vectorized container modification (completely replaces standard for-loop annotations)
        ax.bar_label(bars, padding=4, fontproperties={'weight': 'bold', 'size': 12})
        
        ax.set_title('Number of Genomes per Threat Category', fontsize=15, fontweight='bold')
        ax.set_ylabel('Number of Genomes', fontsize=13)
        ax.spines['top'].set_visible(False)
        ax.spines['right'].set_visible(False)
        
        plt.tight_layout()
        plt.savefig(os.path.join(output_folder_path, "Genome_Threat_Distribution_Barplot.png"), dpi=200)
        plt.close(fig)  
        
        # ==========================================================================
        # FIGURE 2: THREAT CATEGORY PIE CHART
        # Visualize the proportional distribution of threat categories.
        # ==========================================================================

        fig, ax = plt.subplots(figsize=(8, 8))
        ax.pie(counts, labels=category_labels, autopct='%1.1f%%', startangle=140, colors=colors,
               wedgeprops={'edgecolor': 'black', 'linewidth': 1.5}, textprops={'fontsize': 12, 'weight': 'bold'})
        ax.set_title('Distribution of E. coli Threat Categories', fontsize=15, fontweight='bold')
        
        plt.tight_layout()
        plt.savefig(os.path.join(output_folder_path, "Genome_Threat_Distribution_Piechart.png"), dpi=200)
        plt.close(fig)  
        
        print("Visualizations generated successfully.")
        
    except Exception as e:
        print(f"ERROR during visualization: {str(e)}")

# ==========================================
# FINALIZE GENOMIC THREAT REGISTRY
# ==========================================
def finalize_threat_registry(threat_classification_result, plasmid_summary_path, threat_registry_path, organism_config):
    """
    FINALIZE GENOMIC THREAT REGISTRY
   
    Purpose
    Integrate threat classification results with plasmid  profiles, 
    virulence signatures, and AMR burden metrics.
    This function generates the master threat registry used for
    all downstream statistical analyses and reservoir prioritization.

    Workflow
    1. Load threat classification results
    2. Identify virulence gene profiles
    3. Calculate virulence burden
    4. Identify last-resort AMR genes
    5. Calculate AMR burden and MDR status
    6. Integrate plasmid burden
    7. Export final threat registry

    Generated Outputs
    Final_Genomic_Threat_Registry.csv

    Parameters
    threat_classification_csv : str (Threat classification results.)
    plasmid_summary_path : str (PlasmidFinder summary file.)
    output_dir_path : str (Output directory.)
    organism_config : dict (Organism-specific classification rules.)
 
    """
    print("===== THREAT REGISTRY FINALIZATION STARTED =====")
    df = threat_classification_result
    print(f"Loaded {len(df)} genomes from classification file")
    cols = df.columns.tolist()

    # Identify where virulence and AMR gene columns start and end
    idx_x = cols.index('NUM_FOUND_x') # Virulence marker
    idx_y = cols.index('NUM_FOUND_y') # AMR marker

    vir_gene_cols = cols[idx_x + 1 : idx_y]# Extract virulence gene column names
    amr_gene_cols = cols[idx_y + 1 : ] # Extract AMR gene column names
    print(f"Detected {len(vir_gene_cols)} virulence genes")
    print(f"Detected {len(amr_gene_cols)} AMR genes")
    
    # ------------------------------------------
    # Define gene groups used in analysis
    # ------------------------------------------
    hr_stx_targets = organism_config["virulence_genes"]["high_risk"]
    last_resort_targets = organism_config["amr_genes"]["last_resort"]
    mdr_threshold = organism_config["mdr_threshold"]

    # Helper function to determine whether a gene is present
    def is_present(val):
        return str(val).strip() != '.'

    # ==========================================================================
    # STEP 2: CHARACTERIZE VIRULENCE PROFILES
    # Calculate total virulence burden and identify high-risk
    # toxin-associated virulence genes.
    # ==========================================================================
    print("Extracting Virulence Weapon Names & High-Risk Counts...")
    df['Virulence_Burden'] = pd.to_numeric(df['NUM_FOUND_x'], errors='coerce').fillna(0).astype(int) # Convert virulence count column to integer
    # List all virulence gene names
    df['All_Virulence_Genes'] = df.apply(lambda r: ", ".join([g for g in vir_gene_cols if is_present(r[g])]), axis=1)  # Collect all virulence gene names detected in each genome
    
    # Get High-Risk Stx Names and Count
    def get_hr_stx_data(row):
        # We convert 'g' to lowercase so it matches 'stx2a' even if the column is 'Stx2A'
        found = [g for g in vir_gene_cols if is_present(row[g]) and any(t in g.lower() for t in hr_stx_targets)]
        # found = [g for g in vir_gene_cols if is_present(row[g]) and any(t in g for t in hr_stx_targets)] # Find virulence genes matching high-risk targets
        names = ", ".join(found) if found else "None" # Convert list to readable string
        count = len(found)
        return pd.Series([names, count])
        
    df[['High_Risk_Stx_Genes', 'High_Risk_Stx_Count']] = df.apply(get_hr_stx_data, axis=1)  # Create two new columns: gene names and counts

    # ==========================================================================
    # STEP 3: CHARACTERIZE ANTIMICROBIAL RESISTANCE PROFILES
    # Calculate AMR burden, identify last-resort resistance genes,
    # and determine multidrug resistance status.
    # ==========================================================================
    print("Calculating AMR Counts...")
    df['AMR_Burden'] = pd.to_numeric(df['NUM_FOUND_y'], errors='coerce').fillna(0).astype(int)

    # Identify critical last-resort resistance genes
    def get_last_resort(row):
        # Use g.lower() to match 'blactx-m' regardless of original column casing
        found = [g for g in amr_gene_cols if is_present(row[g]) and any(t.lower() in g.lower() for t in last_resort_targets)]
        # found = [g for g in amr_gene_cols if is_present(row[g]) and any(t in g for t in last_resort_targets)]
        return ", ".join(found) if found else "None"
    # Define a helper function to get standard genes (excluding last-resort)
    def get_standard_amr(row):
        # Filter for genes that are present AND NOT in the last_resort_targets list
        found = [g for g in amr_gene_cols if is_present(row[g]) and not any(t.lower() in g.lower() for t in last_resort_targets)]
        return ", ".join(found) if found else "None"
        
    df['Last_Resort_AMR_Genes'] = df.apply(get_last_resort, axis=1) # Store detected last-resort gene name
    df['Last_Resort_AMR_Count'] = df['Last_Resort_AMR_Genes'].apply(lambda x: 0 if x == "None" else len(x.split(',')))  # Count last-resort genes
    df['Standard_AMR_Genes'] = df.apply(get_standard_amr, axis=1)
    df['Standard_AMR_Count'] = df['AMR_Burden'] - df['Last_Resort_AMR_Count']  # Calculate standard AMR genes
    df['Is_MDR'] = df['AMR_Burden'] >= mdr_threshold
    
    # ==========================================================================
    # STEP 4: INTEGRATE PLASMID BURDEN
    # Merge plasmid replicon burden estimates from PlasmidFindersummary outputs.
    # ==========================================================================
    plasmid_df = pd.read_csv(plasmid_summary_path,sep="\t")

    # Strip path extensions from file headers to obtain uniform assembly accessions
    plasmid_df["#FILE"] = plasmid_df["#FILE"].apply(lambda x: os.path.basename(str(x)).replace(".fna", ""))

    # Get plasmid replicon columns
    plasmid_cols = plasmid_df.columns.tolist()
    idx = plasmid_cols.index('NUM_FOUND')

    replicon_cols = plasmid_cols[idx + 1:]

    # List all detected plasmid replicons
    plasmid_df['All_Plasmid_Replicons'] = plasmid_df.apply(
        lambda r: ", ".join(
            [g for g in replicon_cols if str(r[g]).strip() != '.']
        ) or "None",
        axis=1
    )
    # Keep only plasmid burden
    plasmid_df = plasmid_df[['#FILE', 'NUM_FOUND', 'All_Plasmid_Replicons']].rename(
        columns={'NUM_FOUND': 'Plasmid_Burden'}
    )
    # Merge plasmid burden
    df = df.merge(plasmid_df,on='#FILE',how='left')
    df = df.rename(columns={'#FILE': 'accession'})

    # Fill missing values
    df['Plasmid_Burden'] = (df['Plasmid_Burden'].fillna(0).astype(int))
    df['All_Plasmid_Replicons'] = df['All_Plasmid_Replicons'].fillna('None')
    # print(df['Plasmid_Burden'].value_counts())
    print(f"Plasmid burden merged successfully. "
            f"Total genomes: {len(df):,}. "
            f"Genomes with plasmids: {(df['Plasmid_Burden'] > 0).sum():,}"
    )

    # ------------------------------------------
    # STEP 5: EXPORT FINAL GENOMIC THREAT REGISTRY
    # ------------------------------------------
    final_cols = [
        'accession', 'organism','Threat_Level', 'Threat_Category', 'Plasmid_Burden', 'All_Plasmid_Replicons',
        'AMR_Burden', 'Is_MDR', 'Last_Resort_AMR_Count', 'Standard_AMR_Count', 'Last_Resort_AMR_Genes', 'Standard_AMR_Genes',
        'Virulence_Burden', 'High_Risk_Stx_Count', 'High_Risk_Stx_Genes', 'All_Virulence_Genes'
    ]
    
    export_cols = [c for c in final_cols if c in df.columns]
    
    df[export_cols].to_csv(threat_registry_path, index=False)
    print(f"Threat Registry saved to {threat_registry_path}")
    return df[export_cols]


def run_statistical_analysis(registry_path, output_dir_path):
    """
    Statistical validation of threat categories.

    Outputs
    -------
    Threat_Category_Basic_Statistics.csv

    Threat_Category_Burden_Boxplots.png

    Returns
    -------
    hr_category_df
        Category 2 + Category 3 genomes
    """

    # =====================================================
    # LOAD DATA
    # =====================================================

    print("Loading Final Threat Registry...")

    df = pd.read_csv(registry_path)

    df["Threat_Category"] = (
        df["Threat_Category"]
        .astype(str)
    )

    burden_cols = [
        "Virulence_Burden",
        "AMR_Burden",
        "Plasmid_Burden"
    ]

    for col in burden_cols:

        df[col] = pd.to_numeric(
            df[col],
            errors="coerce"
        )

    # =====================================================
    # STEP 1
    # DESCRIPTIVE STATISTICS
    # =====================================================

    print(
        "\n--- BASIC STATISTICS BY THREAT CATEGORY ---"
    )

    stats_df = (
        df.groupby("Threat_Category")[
            burden_cols
        ]
        .describe()
        .round(2)
    )

    stats_out_path = os.path.join(
        output_dir_path,
        "Threat_Category_Basic_Statistics.csv"
    )

    stats_df.to_csv(stats_out_path)

    print(
        f"Statistics saved to: "
        f"{stats_out_path}"
    )

    # =====================================================
    # STEP 2
    # KRUSKAL-WALLIS TESTING
    # =====================================================

    print(
        "\n--- KRUSKAL-WALLIS STATISTICAL VALIDATION ---"
    )

    categories = sorted(
        df["Threat_Category"]
        .dropna()
        .unique()
    )

    def run_kruskal(metric):

        groups = []

        for cat in categories:

            values = (
                df.loc[
                    df["Threat_Category"] == cat,
                    metric
                ]
                .dropna()
            )

            if len(values) > 0:

                groups.append(values)

        if len(groups) < 2:

            return np.nan, np.nan

        try:

            h_stat, p_val = kruskal(
                *groups
            )

            return h_stat, p_val

        except Exception:

            return np.nan, np.nan

    h_stat_vir, p_val_vir = run_kruskal("Virulence_Burden")
    h_stat_amr, p_val_amr = run_kruskal("AMR_Burden")
    h_stat_plasmid, p_val_plasmid = run_kruskal("Plasmid_Burden")

    print(
        f"Virulence Burden -> "
        f"H={h_stat_vir:.2f}, "
        f"p={p_val_vir:.2e}"
    )

    print(
        f"AMR Burden -> "
        f"H={h_stat_amr:.2f}, "
        f"p={p_val_amr:.2e}"
    )

    print(
        f"Plasmid Burden -> "
        f"H={h_stat_plasmid:.2f}, "
        f"p={p_val_plasmid:.2e}"
    )

    # =====================================================
    # STEP 3
    # BURDEN BOXPLOTS
    # =====================================================

    plt.style.use("fast")

    fig, (ax1, ax2, ax3) = plt.subplots(1, 3, figsize=(24, 7))

    # -----------------------------------------------------
    # VIRULENCE
    # -----------------------------------------------------

    sns.boxplot(
        x="Threat_Category",
        y="Virulence_Burden",
        data=df,
        order=categories,
        palette="Oranges",
        hue="Threat_Category",
        linewidth=2,
        ax=ax1
    )

    if ax1.get_legend() is not None:
        ax1.get_legend().remove()

    sns.stripplot(
        x="Threat_Category",
        y="Virulence_Burden",
        data=df,
        order=categories,
        color="black",
        alpha=0.30,
        size=4,
        ax=ax1
    )

    ax1.set_title(
        f"Virulence Burden\n"
        f"(p={p_val_vir:.2e})",
        fontweight="bold"
    )

    ax1.set_xlabel(
        "Threat Category",
        fontweight="bold"
    )

    ax1.set_ylabel(
        "Virulence Burden",
        fontweight="bold"
    )

    ax1.grid(
        axis="y",
        linestyle="--",
        alpha=0.4
    )

    # -----------------------------------------------------
    # AMR
    # -----------------------------------------------------

    sns.boxplot(
        x="Threat_Category",
        y="AMR_Burden",
        data=df,
        order=categories,
        palette="Blues",
        hue="Threat_Category",
        linewidth=2,
        ax=ax2
    )

    if ax2.get_legend() is not None:
        ax2.get_legend().remove()

    sns.stripplot(
        x="Threat_Category",
        y="AMR_Burden",
        data=df,
        order=categories,
        color="black",
        alpha=0.30,
        size=4,
        ax=ax2
    )

    ax2.set_title(
        f"AMR Burden\n"
        f"(p={p_val_amr:.2e})",
        fontweight="bold"
    )

    ax2.set_xlabel(
        "Threat Category",
        fontweight="bold"
    )

    ax2.set_ylabel(
        "AMR Burden",
        fontweight="bold"
    )

    ax2.grid(
        axis="y",
        linestyle="--",
        alpha=0.4
    )

    # -----------------------------------------------------
    # PLASMID
    # -----------------------------------------------------

    sns.boxplot(
        x="Threat_Category",
        y="Plasmid_Burden",
        data=df,
        order=categories,
        palette="Purples",
        hue="Threat_Category",
        linewidth=2,
        ax=ax3
    )

    if ax3.get_legend() is not None:
        ax3.get_legend().remove()

    sns.stripplot(
        x="Threat_Category",
        y="Plasmid_Burden",
        data=df,
        order=categories,
        color="black",
        alpha=0.30,
        size=4,
        ax=ax3
    )

    ax3.set_title(
        f"Plasmid Burden\n"
        f"(p={p_val_plasmid:.2e})",
        fontweight="bold"
    )

    ax3.set_xlabel(
        "Threat Category",
        fontweight="bold"
    )

    ax3.set_ylabel(
        "Plasmid Burden",
        fontweight="bold"
    )

    ax3.grid(
        axis="y",
        linestyle="--",
        alpha=0.4
    )

    plt.tight_layout()
    plot_out_path = os.path.join(output_dir_path,"Threat_Category_Burden_Boxplots.png")
    plt.savefig(plot_out_path, dpi=300, bbox_inches="tight")
    plt.close()
    print(f"Plots saved to: {plot_out_path}")

def select_top_genomes(category_df, category, category_cfg):
    selection = category_cfg["selection"].upper()

    if selection == "NONE":
        return category_df.iloc[0:0]

    if selection == "ALL":
        return category_df

    if selection != "TOP":
        raise ValueError(f"Unsupported selection '{selection}' for category {category}")
    # ----------------------------------------------------
    # Validate TOP configuration
    # ----------------------------------------------------

    if category == 2:

        has_top_amr = "top_amr" in category_cfg
        has_top_virulence = "top_virulence" in category_cfg

        if not (has_top_amr or has_top_virulence):
            raise ValueError(
                "Category 2 selection='TOP' requires at least one of "
                "'top_amr' or 'top_virulence'."
            )

    else:
        required = ["top_n"]

        missing = [key for key in required if key not in category_cfg]

        if missing:
            raise ValueError(
                f"Category {category} selection='TOP' requires "
                f"{', '.join(missing)} in risk_category configuration."
            )

    if category == 3:
        return (category_df.sort_values(
                by=[
                    "Last_Resort_AMR_Count",
                    "AMR_Burden",
                    "has_stx",
                    "Virulence_Burden"
                ],
                ascending=[False, False, False, False]
            ).head(category_cfg["top_n"]))

    if category == 2:
        top_amr = (category_df.sort_values(
                by=[
                    "Last_Resort_AMR_Count",
                    "AMR_Burden"
                ],
                ascending=[False, False]
            ).head(category_cfg["top_amr"]))

        top_virulence = (category_df.sort_values(
                                by=[
                                    "has_stx",
                                    "Virulence_Burden"
                                ],
                                ascending=[False, False]
                            ).head(category_cfg["top_virulence"])
                        )

        return (pd.concat([top_amr, top_virulence], ignore_index=True).drop_duplicates())

    if category == 1:
        return (category_df.sort_values(
                by=[
                    "Virulence_Burden",
                    "has_stx",
                    "AMR_Burden"
                ],
                ascending=[False, False, False]
            ).head(category_cfg["top_n"])
        )

    if category == 0:
        return (category_df.sort_values(
                by=[
                    "AMR_Burden",
                    "Virulence_Burden",
                    "Plasmid_Burden"
                ],
                ascending=[False, False, False]
            ).head(category_cfg["top_n"]))

    raise ValueError(f"Unsupported category: {category}")

def analyze_high_risk_reservoir(threat_csv, top_high_risk_csv, config):
    """
    Select high-risk genomic reservoirs based on the user-defined
    threat category configuration.

    This function performs the following:

    1. Loads the genome threat classification results.
    2. Creates a flag identifying genomes containing high-risk
       Shiga toxin genes (stx2a/stx2d).
    3. Selects genomes from Threat Categories 0–3 according to the
       user-defined `risk_category` configuration.
    4. Supports the following selection modes for each category:
           - ALL  : Include every genome in the category.
           - TOP  : Include the highest-ranked genomes based on
                    category-specific prioritization.
           - NONE : Exclude the category.
    5. Combines the selected genomes into a single high-risk
       reservoir dataset.
    6. Exports the selected genomes to a CSV file for downstream
       Alignment Prep and Assay Design modules.

    Category-specific prioritization
    --------------------------------
    Category 3:
        Ranked by:
            - Last_Resort_AMR_Count
            - AMR_Burden
            - High-risk Stx presence
            - Virulence_Burden

    Category 2:
        Combines:
            - Top genomes by last-resort AMR burden
            - Top genomes by virulence burden

    Category 1:
        Ranked by:
            - Virulence_Burden
            - High-risk Stx presence
            - AMR_Burden

    Category 0:
        Ranked by:
            - AMR_Burden
            - Virulence_Burden
            - Plasmid_Burden

    Parameters
    ----------
    hr_category_df : pandas.DataFrame
        Genome threat classification results.

    top_high_risk_csv : str
        Output CSV containing the selected high-risk genomes.

    output_dir_path : str
        Directory where analysis outputs will be written.

    config : dict
        Feature Risk configuration dictionary containing the
        `risk_category` selection settings.

    Returns
    -------
    pandas.DataFrame
        DataFrame containing the selected high-risk genomes that
        will be used by downstream Alignment Prep and Assay Design
        modules.

    Raises
    ------
    ValueError
        If no genomes are selected based on the user-defined
        `risk_category` configuration.
    """
    # ==========================================
    # INITIAL SETUP
    # ==========================================
    # df = pd.read_csv(hr_category_csv) 
    df = pd.read_csv(threat_csv)
    df['has_stx'] = df['High_Risk_Stx_Count'] > 0 # Create flag for high-risk Stx genes (stx2a / stx2d)
    df['Threat_Category'] = df['Threat_Category'].astype(int) # Ensure Threat_Category is numeric for filtering

    # ==========================================================================
    # STEP 1: IDENTIFY HIGH-RISK GENOMIC RESERVOIRS
    # Select genomes according to user configuration.
    # ==========================================================================
    print("Selecting high-risk genomic reservoirs...")

    risk_cfg = config["risk_category"]
    selected_groups = []

    for category_str, category_cfg in risk_cfg.items():

        category = int(category_str)
        category_df = (df[df["Threat_Category"] == category].copy())

        if category_df.empty:
            print(f"Category {category}: No genomes found.")
            continue

        selected = select_top_genomes(category_df, category, category_cfg)

        print(
            f"Category {category}: "
            f"{len(selected)} genomes selected "
            f"({category_cfg['selection']})"
        )

        if not selected.empty:
            selected_groups.append(selected)

    if not selected_groups:
        raise ValueError("No genomes selected. Check risk_category configuration.")

    high_risk_list = (pd.concat(selected_groups,ignore_index=True).drop_duplicates())

    print(f"Total high-risk genomes selected: {len(high_risk_list)}")
    
    summary_cols = [
        'accession', 'Threat_Level', 'Threat_Category','organism','Plasmid_Burden',
        'Virulence_Burden', 'AMR_Burden', 'Last_Resort_AMR_Count', 'Last_Resort_AMR_Genes', 
        'has_stx', 'High_Risk_Stx_Genes', 'All_Plasmid_Replicons'
    ]
    # Keep only available columns (prevents errors if some columns are missing)
    existing_cols = [col for col in summary_cols if col in high_risk_list.columns]
    # Save final high-risk genome dataset
    # csv_out_path = os.path.join(output_dir_path, 'Top_High_Risk_Genomes_Final.csv')
    high_risk_list[existing_cols].to_csv(top_high_risk_csv, index=False)
    print(f"Final List saved to: {top_high_risk_csv}")


def generate_scatterplot_selected_category(threat_registry_path, config, output_dir_path):
    # ==========================================
    # BUBBLE SCATTER PLOT
    # Visualize only the selected genomes
    # ==========================================

    print("Generating Bubble Scatterplot...")

    df = pd.read_csv(threat_registry_path)
    df['has_stx'] = df['High_Risk_Stx_Count'] > 0 # Create flag for high-risk Stx genes (stx2a / stx2d)
 
    scatter_categories = config["scatterplot"]["categories"]

    print(f"Selected Categories for scatterplot: {scatter_categories}")

    # Convert a single integer to a list
    if isinstance(scatter_categories, int):
        scatter_categories = [scatter_categories]

    # Validate type
    if not isinstance(scatter_categories, list):
        print("'scatterplot.categories' must be an integer or a list of integers. Skipping")
        return

    df = df[df["Threat_Category"].isin(scatter_categories)]

    if df.empty:
        print("No genomes found or invalid category for the selected scatterplot categories. Skipping scatter plot generation.")
        return

    selected_df = df[df["Threat_Category"].isin(scatter_categories)]

    plt.style.use("fast")
    plt.figure(figsize=(13, 8))

    sns.set_theme(
        style="whitegrid",
        rc={
            "axes.edgecolor": ".15",
            "axes.linewidth": 1.25
        }
    )

    # ----------------------------------------------------
    # Category colors
    # ----------------------------------------------------

    category_styles = {
        0: {
            "face": "#95A5A6",
            "edge": "#5D6D7E",
            "label": "Category 0"
        },
        1: {
            "face": "#2ECC71",
            "edge": "#1E8449",
            "label": "Category 1"
        },
        2: {
            "face": "#E63946",
            "edge": "#900C3F",
            "label": "Category 2"
        },
        3: {
            "face": "#4A90E2",
            "edge": "#104E8B",
            "label": "Category 3"
        }
    }

    legend_handles = []

    # ----------------------------------------------------
    # Plot every selected category
    # ----------------------------------------------------

    for category in sorted(selected_df["Threat_Category"].unique()):

        category_df = selected_df[
            selected_df["Threat_Category"] == category
        ]

        if category_df.empty:
            continue

        style = category_styles.get(
            category,
            {
                "face": "gray",
                "edge": "black",
                "label": f"Category {category}"
            }
        )

        bubble_sizes = (
            category_df["Last_Resort_AMR_Count"]
            .fillna(0)
            * 35
            + 40
        )

        plt.scatter(
            category_df["Virulence_Burden"],
            category_df["AMR_Burden"],
            s=bubble_sizes,
            color=style["face"],
            edgecolor=style["edge"],
            linewidth=1.2,
            alpha=0.60,
            label="_nolegend_"
        )

        legend_handles.append(
            Line2D(
                [0],
                [0],
                marker="o",
                color="w",
                label=style["label"],
                markerfacecolor=style["face"],
                markeredgecolor=style["edge"],
                markersize=10
            )
        )

    # ----------------------------------------------------
    # Highlight genomes carrying high-risk Stx genes
    # ----------------------------------------------------

    stx_df = selected_df[
        selected_df["has_stx"]
    ]

    if not stx_df.empty:

        plt.scatter(
            stx_df["Virulence_Burden"],
            stx_df["AMR_Burden"],
            s=90,
            color="#8E44AD",
            marker="X",
            linewidth=1.5,
            label="_nolegend_"
        )

        legend_handles.append(
            Line2D(
                [0],
                [0],
                marker="X",
                color="w",
                label="Has stx2a / \nstx2d",
                markerfacecolor="#8E44AD",
                markersize=10
            )
        )

    # ----------------------------------------------------
    # Labels
    # ----------------------------------------------------

    plt.xlabel(
        "Virulence Burden (Total Genes)",
        fontsize=14,
        fontweight="bold"
    )

    plt.ylabel(
        "AMR Burden (Total Genes)",
        fontsize=14,
        fontweight="bold"
    )
    plt.grid(linestyle="-", which="major", color="#B0B0B0", linewidth=0.8, alpha=0.8 )

    # ----------------------------------------------------
    # Threat Category Legend
    # ----------------------------------------------------

    legend_categories = plt.legend(
        handles=legend_handles,
        title="Threat Category",
        loc="upper left",
        bbox_to_anchor=(1.01, 1.00),
        frameon=True,
        edgecolor="gray",
        borderaxespad=0
    )

    plt.setp(
        legend_categories.get_title(),
        fontweight="bold"
    )

    plt.gca().add_artist(legend_categories)

    # ----------------------------------------------------
    # Bubble Size Legend
    # ----------------------------------------------------

    max_amr = int(
        selected_df["Last_Resort_AMR_Count"]
        .fillna(0)
        .max()
    )

    if max_amr <= 5:

        bubble_values = list(
            range(
                1,
                max_amr + 1
            )
        )

    else:

        bubble_values = sorted(
            set(
                np.linspace(
                    1,
                    max_amr,
                    5,
                    dtype=int
                )
            )
        )

    legend_bubbles = plt.legend(
        handles=[
            plt.scatter(
                [],
                [],
                s=(x * 35 + 40),
                color="#A8DADC",
                edgecolor="#457B9D"
            )
            for x in bubble_values
        ],
        labels=[
            f"{x} Gene{'s' if x > 1 else ''}"
            for x in bubble_values
        ],
        title="Last-Resort\nAMR Genes",
        loc="upper left",
        bbox_to_anchor=(1.02, 0.65),
        frameon=True,
        edgecolor="gray",
        borderaxespad=0,
        fontsize=10
    )

    plt.setp(
        legend_bubbles.get_title(),
        fontweight="bold"
    )
    # ----------------------------------------------------
    # Title
    # ----------------------------------------------------

    categories = ", ".join(
        str(x)
        for x in sorted(
            selected_df["Threat_Category"].unique()
        )
    )

    plt.title(
        f"Genomic Threat Landscape (Categories {categories})\n"
        "Bubble Size = Last-Resort AMR Gene Count",
        fontsize=16,
        fontweight="bold",
        pad=10
    )

    categories_num = "_".join(
        str(x)
        for x in sorted(
            selected_df["Threat_Category"].unique()
        )
    )

    plot_out_path = os.path.join(output_dir_path, f"Category_{categories_num}_Scatterplot.png")
    plt.savefig(plot_out_path, dpi=300, bbox_inches="tight", pad_inches=0.4)
    plt.close()

    print(f"Scatterplot saved to: {plot_out_path}")

def generate_high_risk_stacked_bar(top_high_risk_csv, output_dir):
    """
    Generate a stacked horizontal bar chart visualizing the distribution
    of last-resort AMR genes across user-selected threat categories.

    This function:
    - Loads the user-selected high-risk genome dataset generated during
        reservoir selection.
    - Creates informative labels including category, strain, accession, taxonomy ID, and diversity group
    - Detects high-risk toxin genes (stx2a / stx2d) and annotates labels
    - Extracts and cleans last-resort AMR gene data
    - Constructs a gene-by-genome matrix (cross-tabulation)
    - Generates a stacked bar chart where:
        • Each bar = one genome
        • Each segment = one AMR gene
    - Highlights:
        • Category 3 strains (bold navy)
        • Toxin-positive strains (bold italic purple)
    - Saves a high-resolution plot

    Parameters:
    ----------
    top_high_risk_csv : str
        Path to CSV containing selected high-risk genomes

    output_dir : str
        Directory where output plot will be saved

    Output:
    -------
    high_risk_StackedBar.png
    """

    # ==========================================
    # INITIAL SETUP
    # ==========================================
    print("Loading selected high-risk reservoir datasets...")
    df = pd.read_csv(top_high_risk_csv)
    
    # Ensure Threat Category is an integer for consistent formatting
    df['Threat_Category'] = df['Threat_Category'].astype(int)

    df = df.sort_values(
            by=[
                "Threat_Category",
                "Last_Resort_AMR_Count",
                "AMR_Burden",
                "Virulence_Burden"
            ],
            ascending=[False, False, False, False]
        )
    TOP_N = 25

    if len(df) > TOP_N:

        print(
            f"Displaying top {TOP_N} genomes "
            f"out of {len(df)}."
        )

        df = df.head(TOP_N)

    # ==========================================
    # 1. DATA PREPARATION & LABEL CREATION
    # ==========================================
    gene_data = []      # Stores gene-level records (long format)
    ordered_labels = [] # Maintains original ranking order for plotting
    
    for _, row in df.iterrows():

        accession = str(row["accession"]).strip()
        category = int(row["Threat_Category"])

        toxin_marker = ""

        if pd.notna(row.get("High_Risk_Stx_Genes")):

            toxin_genes = str(row["High_Risk_Stx_Genes"]).strip()

            if toxin_genes not in ["", "None", "nan"]:

                toxin_marker = f" [+{toxin_genes}]"

        label = (
            f"Cat {category} | "
            f"{accession}"
            f"{toxin_marker}"
        )

        # ordered_labels.append(label)
        if label not in ordered_labels:
            ordered_labels.append(label)

        # genes_raw = str(
        #     row["Last_Resort_AMR_Genes"]
        # )

        # if genes_raw in ["", "None", "nan"]:
        #     continue

        genes_raw = str(
            row.get(
                "Last_Resort_AMR_Genes",
                ""
            )
            ).strip()

        if genes_raw.lower() in [
            "",
            "none",
            "nan"
            ]:
            continue

        for gene in genes_raw.split(","):

            gene = gene.strip()

            clean_gene = (
                gene.rsplit("_", 1)[0]
                if "_" in gene
                else gene
            )

            gene_data.append({
                "Genome": label,
                "Gene": clean_gene
            })
    # Safety check: stop if no AMR genes found
    if not gene_data:
        print("Warning: No Last Resort Genes found in this dataset to plot.")
        return

    # ==========================================
    # 2. CREATE GENE MATRIX (CROSSTAB)
    # ==========================================
    df_genes = pd.DataFrame(gene_data)

    # Create matrix: rows = genomes, columns = genes
    # pivot_df = pd.crosstab(df_genes['Accession_Label'], df_genes['Gene'])
    pivot_df = pd.crosstab(df_genes["Genome"],df_genes["Gene"])
    # Align with original ranking order and fill missing values
    pivot_df = pivot_df.reindex(ordered_labels).fillna(0)

    # Reverse order so highest-risk genomes appear at the top
    pivot_df = pivot_df.iloc[::-1]

    # ==========================================
    # 3. PLOT GENERATION
    # ==========================================
    print("Generating Stacked Bar Chart...")
    plt.style.use('fast')
    figure_height = max(8,len(pivot_df) * 0.45)
    fig, ax = plt.subplots(figsize=(15, figure_height))
    sns.set_theme(style="whitegrid", rc={"axes.edgecolor": ".15", "axes.linewidth": 1.25})
    # Highlight Category genomes
    category_styles = {
            0: ("#5D6D7E", "normal"),
            1: ("#1E8449", "bold"),
            2: ("#900C3F", "bold"),
            3: ("#1D3557", "bold")
        }
    # ==========================================
    # COLOR PALETTE (HIGH CONTRAST)
    # ==========================================
    # Distinct colors ensure each AMR gene is visually separable
    distinct_colors = [
        '#e6194b', '#3cb44b', '#ffe119', '#4363d8', '#f58231', 
        '#911eb4', '#46f0f0', '#f032e6', '#bcf60c', '#fabebe', 
        '#008080', '#e6beff', '#9a6324', '#fffac8', '#800000', 
        '#aaffc3', '#808000', '#ffd8b1', '#000075', '#808080'
    ]
    
    # Match number of colors to number of genes
    num_genes = len(pivot_df.columns)
    # cmap = ListedColormap(distinct_colors[:num_genes])
    if num_genes <= len(distinct_colors):
        cmap = ListedColormap(distinct_colors[:num_genes])
    else:
        cmap = colormaps.get_cmap("tab20").resampled(num_genes)

    # # Create stacked horizontal bar chart
    # ax = pivot_df.plot(
    #     kind='barh', 
    #     stacked=True, 
    #     colormap=cmap, 
    #     # ax=plt.gca(), 
    #     ax=ax, 
    #     edgecolor='black', 
    #     linewidth=1.0
    # )
    ax = pivot_df.plot(
        kind="barh",
        stacked=True,
        colormap=cmap,
        ax=ax,
        edgecolor="black",
        linewidth=1.0,
        legend=False
    )

    selected_categories = ", ".join(
        map(
            str,
            sorted(df["Threat_Category"].unique())
        )
    )

    plt.title(
        f"Top {len(df)} Selected Category Genomes\n"
        f"Last-Resort AMR Profiles (Categories {selected_categories})",
        fontsize=18,
        fontweight="bold",
        pad=15
    )    

    plt.xlabel('Total Critical "Last-Resort" AMR Genes', fontsize=14, fontweight='bold')
    # plt.ylabel('Threat Category | Strain (Acc | TaxID) | Diversity_Group', fontsize=14, fontweight='bold')
    plt.ylabel("Threat Category | Accession", fontsize=14,fontweight="bold")

    gene_handles = []

    for gene, color in zip(pivot_df.columns, cmap.colors):

        gene_handles.append(
            Patch(
                facecolor=color,
                edgecolor="black",
                label=gene
            )
        )
    gene_legend = ax.legend(
        handles=gene_handles,
        title="Last-Resort AMR Genes",
        loc="upper left",
        bbox_to_anchor=(1.02, 1.0),
        fontsize=9,
        title_fontsize=10,
        frameon=True,
        edgecolor="gray"
    )

    ax.add_artist(gene_legend)

    # Ensure integer ticks on X-axis
    max_genes = int(pivot_df.sum(axis=1).max())
    plt.xticks(range(0, max_genes + 2), fontsize=12)
    
    # ==========================================
    # 5. DYNAMIC LABEL HIGHLIGHTING
    # ==========================================
    plt.draw()  # Ensure labels are rendered before modifying


    for text in ax.get_yticklabels():

        label = text.get_text()

        try:

            category = int(
                label.split("|")[0]
                    .replace("Cat", "")
                    .strip()
            )

        except Exception:

            continue

        color, weight = category_styles.get(
            category,
            ("black", "normal")
        )

        text.set_color(color)
        text.set_fontweight(weight)

        if "[+stx" in label:
            text.set_fontweight('bold')
            text.set_fontstyle("italic")

    plt.yticks(fontsize=11)

    # ==========================================
    # 6. SAVE OUTPUT
    # ==========================================
    # plt.subplots_adjust(left=0.20, right=0.20, top=0.92,bottom=0.10)
    plot_out_path = os.path.join(output_dir, 'High_Risk_Stacked_Barplot.png')

    plt.savefig(plot_out_path, dpi=300, bbox_inches='tight', bbox_extra_artists=(gene_legend,), pad_inches=0.1)

    plt.close()
    
    print(f"✅ Stacked Bar chart successfully saved to: {plot_out_path}")


def build_mobilome_matrix_from_registry(top_high_risk_csv, config, output_dir):
    """
    Generate Global Mobilome Connectivity Matrix directly
    from Top_High_Risk.csv.

    Uses config-driven filtering:
        global_rules.amr_prefixes
        global_rules.plasmid_prefixes

    Output:
        Global_Mobilome.png
    """

    print("Loading high-risk registry...")

    df = pd.read_csv(top_high_risk_csv)

    amr_prefixes = [
        p.lower()
        for p in config["global_rules"]["amr_prefixes"]
    ]

    plasmid_prefixes = [
        p.lower()
        for p in config["global_rules"]["plasmid_prefixes"]
    ]

    # =====================================================
    # BUILD FEATURE TABLE
    # =====================================================

    records = []

    for _, row in df.iterrows():

        accession = str(row["accession"]).strip()

        # -------------------------------------------------
        # AMR GENES
        # -------------------------------------------------

        amr_genes = str(row["Last_Resort_AMR_Genes"]).split(",")

        for gene in amr_genes:

            gene = gene.strip()

            if gene in ["", "None", "nan"]:
                continue

            if any(
                gene.lower().startswith(prefix)
                for prefix in amr_prefixes
            ):

                records.append({
                    "accession": accession,
                    "feature": gene,
                    "feature_type": "AMR"
                })

        # -------------------------------------------------
        # PLASMID REPLICONS
        # -------------------------------------------------

        plasmids = str(row["All_Plasmid_Replicons"]).split(",")

        for plasmid in plasmids:

            plasmid = plasmid.strip()

            if plasmid in ["", "None", "nan"]:
                continue

            if any(
                plasmid.lower().startswith(prefix)
                for prefix in plasmid_prefixes
            ):

                records.append({
                    "accession": accession,
                    "feature": plasmid,
                    "feature_type": "PLASMID"
                })

    feature_df = pd.DataFrame(records)

    if feature_df.empty:

        print(
            "No AMR or plasmid features matched "
            "config rules."
        )

        return

    # =====================================================
    # CREATE BINARY MATRIX
    # =====================================================

    matrix = pd.crosstab(
        feature_df["accession"],
        feature_df["feature"]
    )

    matrix = (
        matrix > 0
    ).astype(int)

    # =====================================================
    # FEATURE ORDERING
    # =====================================================

    amr_features = sorted(
        feature_df.loc[
            feature_df["feature_type"] == "AMR",
            "feature"
        ].unique()
    )

    plasmid_features = sorted(
        feature_df.loc[
            feature_df["feature_type"] == "PLASMID",
            "feature"
        ].unique()
    )

    ordered_features = (
        amr_features +
        plasmid_features
    )

    matrix = matrix.reindex(
        columns=ordered_features,
        fill_value=0
    )
    # =====================================================
    # SELECT TOP GENOMES FOR VISUALIZATION
    # =====================================================

    top_n = ( config.get("mobilome_heatmap", {}) .get("top_n", 30))

    # Top_High_Risk.csv is already ranked
    df = df.head(top_n)

    ordered_accessions = (
        df["accession"]
        .astype(str)
        .tolist()
    )

    matrix = matrix.reindex(
        index=ordered_accessions,
        fill_value=0
    )

    # =====================================================
    # COLOR ENCODING
    #
    # 0 = absent
    # 1 = plasmid
    # 2 = AMR
    # =====================================================

    display_matrix = matrix.copy()

    for col in amr_features:

        display_matrix[col] = (
            display_matrix[col]
            .replace(1, 2)
        )

    cmap = ListedColormap([
        "#ecf0f1",   # absent
        "#2980b9",   # plasmid
        "#c0392b"    # AMR
    ])

    # =====================================================
    # FIGURE
    # =====================================================

    fig_height = max(5, len(display_matrix) * 0.40)

    fig = plt.figure(figsize=(18, fig_height))

    gs = fig.add_gridspec(
        nrows=2,
        ncols=1,
        height_ratios=[0.12, 0.88]
    )

    header_ax = fig.add_subplot(gs[0])

    ax = fig.add_subplot(gs[1])

    header_ax.axis("off")

    sns.heatmap(
        display_matrix,
        cmap=cmap,
        cbar=False,
        linewidths=1.5,
        linecolor="white",
        ax=ax,
        square=False
    )

    # =====================================================
    # CATEGORY LABELS
    # =====================================================

    accession_to_category = (
        df.set_index("accession")["Threat_Category"]
        .astype(int)
        .to_dict()
    )


    new_labels = []

    for label in ax.get_yticklabels():

        accession = label.get_text()
        category = accession_to_category.get(accession,"?")

        new_labels.append(f"Cat{category}|{accession}")

    ax.set_yticklabels(
        new_labels,
        rotation=0
    )
    category_styles = {
        0: ("#5D6D7E", "normal"),
        1: ("#1E8449", "bold"),
        2: ("#900C3F", "bold"),
        3: ("#1D3557", "bold")
    }

    for label in ax.get_yticklabels():

        text = label.get_text()

        try:
            category = int(
                text.split("|")[0]
                    .replace("Cat", "")
                    .strip()
            )
        except Exception:
            continue

        color, weight = category_styles.get(
            category,
            ("black", "normal")
        )

        label.set_color(color)
        label.set_fontweight(weight)
        label.set_fontsize(10)

    # =====================================================
    # TITLES
    # =====================================================

    selected_categories = ", ".join(
        map(
            str,
            sorted(df["Threat_Category"].unique())
        )
    )

    fig.suptitle(
        f"Top {len(df)} Selected Genomes\n"
        f"Global Mobilome Connectivity Matrix "
        f"(Categories {selected_categories})",
        fontsize=18,
        fontweight="bold",
        y=0.99
    )
    ax.axvline(
        x=len(amr_features),
        color="black",
        linewidth=4
    )

    header_ax.text(
        0.25,
        0.4,
        "AMR GENES (LETHAL SHIELDS)",
        ha="center",
        va="center",
        fontsize=15,
        fontweight="bold",
        color="#c0392b"
    )

    header_ax.text(
        0.75,
        0.4,
        "PLASMID REPLICONS (VEHICLES)",
        ha="center",
        va="center",
        fontsize=15,
        fontweight="bold",
        color="#2980b9"
    )

    ax.set_ylabel(
        "High-Risk Genomes",
        fontsize=14,
        fontweight="bold"
    )

    ax.set_xlabel("")

    ax.set_xticklabels(
        ax.get_xticklabels(),
        rotation=45,
        ha="right",
        fontsize=10,
        fontweight="bold"
    )

    plt.subplots_adjust(
        top=0.90,
        hspace=0.02
    )

    output_file = os.path.join(
        output_dir,
        "Global_Mobilome.png"
    )

    plt.savefig(
        output_file,
        dpi=300,
        bbox_inches="tight", pad_inches=0.5
    )

    plt.close()

    print(
        f"Generated mobilome matrix: "
        f"{output_file}"
    )

###############################################################################
# MAIN
###############################################################################

def main():

    args = parse_arguments()

    # Read config json
    organism_config, config = load_config(args.config, args.organism)

    # threat_classification_csv = os.path.join(args.outdir, "final_threat_classification.csv")       
    df_results = classify_genomes(args.virulence, args.amr, organism_config, args.organism)

    if df_results is not None:
        visualize_threat_distribution(df_results, args.outdir)

        threat_registry_path = os.path.join(args.outdir, 'Genomic_Threat_Registry.csv')
        finalize_threat_registry(df_results, args.plasmid, threat_registry_path, organism_config)
        run_statistical_analysis(threat_registry_path, args.outdir)

        #High-risk analysis
        selected_threat_registry = os.path.join(args.outdir, "Selected_Genomic_Threat_Registry.csv")
        analyze_high_risk_reservoir(threat_registry_path,selected_threat_registry, config)
        generate_scatterplot_selected_category(threat_registry_path, config, args.outdir)

        # Final plot
        generate_high_risk_stacked_bar(selected_threat_registry, args.outdir)
        # #heatmap 
        build_mobilome_matrix_from_registry(selected_threat_registry, config, args.outdir)



if __name__ == "__main__":
    main()       

