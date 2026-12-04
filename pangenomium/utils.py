"""Common utility functions for pangenomium commands"""
import os
import sys
from loguru import logger

def create_directory(path):
    """Create directory if it doesn't exist"""
    os.makedirs(path, exist_ok=True)
    return path

def setup_directories(output_directory, subdirectory=None):
    """Setup standard directory structure for pangenomium workflows
    
    Args:
        output_directory: Base output directory
        subdirectory: Optional subdirectory name for command-specific isolation
                     (e.g., 'genome_clustering', 'protein_clustering')
    
    Returns dict with keys: project, output, intermediate, log, tmp
    
    Note: If subdirectory is provided, intermediate and tmp are namespaced
          but output and log remain shared for easier access to results
    """
    directories = {
        "project": create_directory(output_directory),
    }
    
    # Shared directories (all commands write here)
    directories["output"] = create_directory(os.path.join(directories["project"], "output"))
    directories["log"] = create_directory(os.path.join(directories["project"], "log"))
    
    # Command-specific directories (isolated per command)
    if subdirectory:
        directories["intermediate"] = create_directory(
            os.path.join(directories["project"], "intermediate", subdirectory)
        )
        directories["tmp"] = create_directory(
            os.path.join(directories["project"], "tmp", subdirectory)
        )
    else:
        directories["intermediate"] = create_directory(
            os.path.join(directories["project"], "intermediate")
        )
        directories["tmp"] = create_directory(
            os.path.join(directories["project"], "tmp")
        )
    
    # Set TMPDIR environment variable
    os.environ["TMPDIR"] = directories["tmp"]
    
    return directories

def setup_logger(log_directory=None, log_filename="pangenomium.log"):
    """Setup loguru logger with file and console outputs
    
    Args:
        log_directory: Directory for log file (if None, logs to console only)
        log_filename: Name of log file
    """
    # Remove default handler
    logger.remove()
    
    # Add console handler with INFO level
    logger.add(
        sys.stderr,
        format="<green>{time:YYYY-MM-DD HH:mm:ss}</green> | <level>{level: <8}</level> | <level>{message}</level>",
        level="INFO"
    )
    
    # Add file handler if log directory specified
    if log_directory:
        log_path = os.path.join(log_directory, log_filename)
        logger.add(
            log_path,
            format="{time:YYYY-MM-DD HH:mm:ss} | {level: <8} | {message}",
            level="DEBUG"
        )
    
    return logger

def get_protein_cluster_prevalence(df_input):
    """Generate genome × protein_cluster prevalence matrix

    Args:
        df_input: DataFrame with 3 columns [id_genome, id_protein, id_protein_cluster]

    Returns:
        DataFrame with genomes as rows, protein clusters as columns, integer counts as values
    """
    import numpy as np
    import pandas as pd

    genomes = sorted(df_input.iloc[:, 0].unique())
    clusters = sorted(df_input.iloc[:, 2].unique())

    A = np.zeros((len(genomes), len(clusters)), dtype=int)

    for _, (id_genome, id_protein, id_cluster) in df_input.iterrows():
        i = genomes.index(id_genome)
        j = clusters.index(id_cluster)
        A[i, j] += 1

    df_output = pd.DataFrame(A, index=genomes, columns=clusters)
    df_output.index.name = "id_genome"
    df_output.columns.name = "id_protein_cluster"

    return df_output

def get_protein_cluster_sets(df_prevalence):
    """Group protein clusters by their genome membership pattern.

    Args:
        df_prevalence: DataFrame with genomes as rows, protein clusters as columns (numeric values)

    Returns:
        DataFrame indexed by id_genome_set (frozenset of genome IDs), with columns:
            n_protein_clusters: number of protein clusters in this genome set
            protein_clusters: set of protein cluster IDs
    """
    import pandas as pd
    from collections import defaultdict

    df_boolean = df_prevalence > 0

    genome_set_to_pcs = defaultdict(set)
    for pc in df_boolean.columns:
        genome_set = frozenset(df_boolean.index[df_boolean[pc]])
        genome_set_to_pcs[genome_set].add(pc)

    data = [
        {"id_genome_set": gs, "n_protein_clusters": len(pcs), "protein_clusters": pcs}
        for gs, pcs in sorted(genome_set_to_pcs.items(), key=lambda x: -len(x[1]))
    ]

    df_output = pd.DataFrame(data).set_index("id_genome_set")
    df_output.index.name = "id_genome_set"
    return df_output

def _patch_upsetplot_cow_compat():
    """Patch upsetplot 0.9.0 for pandas ≥3.0 Copy-on-Write compatibility."""
    import upsetplot.plotting as _up
    if getattr(_up, "_cow_patched", False):
        return
    _orig = _up.UpSet.plot_matrix
    import numpy as np
    import pandas as pd

    def _plot_matrix_fixed(self, ax):
        ax = self._reorient(ax)
        data = self.intersections
        n_cats = data.index.nlevels
        inclusion = data.index.to_frame().values
        styles = [
            [
                self.subset_styles[i]
                if inclusion[i, j]
                else {"facecolor": self._other_dots_color, "linewidth": 0}
                for j in range(n_cats)
            ]
            for i in range(len(data))
        ]
        styles = sum(styles, [])
        style_columns = {
            "facecolor": "facecolors",
            "edgecolor": "edgecolors",
            "linewidth": "linewidths",
            "linestyle": "linestyles",
            "hatch": "hatch",
        }
        styles = (
            pd.DataFrame(styles)
            .reindex(columns=style_columns.keys())
            .astype({"facecolor": "O", "edgecolor": "O", "linewidth": float, "linestyle": "O", "hatch": "O"})
        )
        styles["linewidth"] = styles["linewidth"].fillna(1)
        styles["facecolor"] = styles["facecolor"].fillna(self._facecolor)
        styles["edgecolor"] = styles["edgecolor"].fillna(styles["facecolor"])
        styles["linestyle"] = styles["linestyle"].fillna("solid")
        del styles["hatch"]

        x = np.repeat(np.arange(len(data)), n_cats)
        y = np.tile(np.arange(n_cats), len(data))

        if self._element_size is not None:
            s = (self._element_size * 0.35) ** 2
        else:
            s = 200
        ax.scatter(
            *self._swapaxes(x, y),
            s=s,
            zorder=10,
            **{v: styles[k].to_numpy() for k, v in style_columns.items() if k in styles.columns},
        )

        if self._element_size is not None:
            line_width = 0.6 * s**0.5
        else:
            line_width = 1
        for i in range(len(data)):
            if not inclusion[i].any():
                continue
            active = np.where(inclusion[i])[0]
            ax.plot(
                *self._swapaxes([i] * len(active), active),
                lw=line_width,
                color=self.subset_styles[i].get("edgecolor", self._facecolor),
                zorder=5,
            )

        ax.set_frame_on(False)
        ax.tick_params(axis="both", which="both", length=0)
        ax.set_yticks(range(n_cats))
        ax.set_yticklabels(data.index.names, rotation=0 if self._horizontal else -90)
        ax.xaxis.set_visible(False)
        ax.set_ylim((-1, n_cats))
        ax.set_xlim((-0.5, len(data) - 0.5))

    _up.UpSet.plot_matrix = _plot_matrix_fixed
    _up._cow_patched = True


def generate_upsetplot(df_prevalence, output_filepath):
    """Generate an UpSet plot from a prevalence matrix.

    Args:
        df_prevalence: DataFrame with genomes as rows, protein clusters as columns (numeric values)
        output_filepath: Full path for the output file (including extension)

    Returns:
        output_filepath on success, None if skipped
    """
    if df_prevalence.shape[0] < 2:
        logger.warning(f"Skipping UpSet plot for {output_filepath}: need ≥2 genomes, got {df_prevalence.shape[0]}")
        return None

    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    from upsetplot import from_indicators, UpSet

    _patch_upsetplot_cow_compat()

    df_boolean = (df_prevalence > 0).T
    data = from_indicators(df_boolean)
    upset = UpSet(data, subset_size="count")
    upset.plot()
    plt.savefig(output_filepath, bbox_inches="tight")
    plt.close("all")

    return output_filepath


def print_header(version, n_jobs, additional_info=None):
    """Print standard configuration header using loguru
    
    Args:
        version: Script version
        n_jobs: Number of threads
        additional_info: Dict of additional key-value pairs to print
    """
    from pyexeggutor import get_timestamp
    
    logger.info("="*80)
    logger.info("Configuration")
    logger.info("-"*80)
    logger.info(f"Python version: {sys.version.split()[0]}")
    logger.info(f"Python path: {sys.executable}")
    logger.info(f"Script version: {version}")
    logger.info(f"Moment: {get_timestamp()}")
    logger.info(f"Directory: {os.getcwd()}")
    logger.info(f"Commands: {' '.join(sys.argv)}")
    logger.info(f"Threads: {n_jobs}")
    
    if additional_info:
        for key, value in additional_info.items():
            logger.info(f"{key}: {value}")
    
    logger.info("="*80)
