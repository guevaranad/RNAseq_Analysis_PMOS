# Differentially Expressed Genes Heatmap Configuration

class HeatmapDEGConfig:

    def __init__(self):

        # DEG selection parameters
        self.padj_threshold = 0.05
        self.top_n_genes = 50

        # Sample ordering
        self.sample_order = [
            "WT_2", "WT_1", "WT_3",
            "KO_3", "KO_1", "KO_2"
        ]

        # Heatmap color scale
        self.cmap = "RdBu_r"
        self.vmin = -2
        self.vmax = 2
        self.center = 0
        self.colorbar_ticks = [-2, -1, 0, 1, 2]

        # Clustering parameters
        self.row_cluster = True
        self.col_cluster = False

        # Heatmap formatting parameters
        self.figure_size = (10, 12)
        self.dendrogram_ratio = (0.18, 0.18)
        self.plot_dpi = 300

        # Sample annotation colors
        self.wt_color = "skyblue"
        self.ko_color = "salmon"