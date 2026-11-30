# Heatmap Configuration

class HeatmapConfig:

    def __init__(self):

        # Gene filtering parameters
        self.min_expression = 1
        self.min_samples = 2
        self.top_n_genes = 50

        # Gene selection parameters
        self.ascending_variance = False

        # Z-score color scale
        self.vmin = -2
        self.vmax = 2
        self.center = 0

        # Clustering parameters
        self.row_cluster = True
        self.col_cluster = True
        self.metric = "euclidean"
        self.method = "average"

        # Heatmap formatting parameters
        self.cmap = "RdBu_r"
        self.figure_size = (10, 12)
        self.dendrogram_ratio = (0.18, 0.18)
        self.colorbar_ticks = [-2, -1, 0, 1, 2]
        self.plot_dpi = 300