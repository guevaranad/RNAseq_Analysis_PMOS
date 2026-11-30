
# PCA Configuration

class PCAConfig:

    def __init__(self):

        # Gene filtering parameters
        self.min_expression = 1
        self.min_samples = 2
        self.top_n_genes = 500

        # PCA parameters
        self.n_components = 2

        # Plot formatting parameters
        self.figure_size = (8, 6)
        self.point_size = 100
        self.grid_alpha = 0.3
        self.plot_dpi = 300
