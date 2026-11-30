# Volcano Plot Configuration

class VolcanoConfig:

    def __init__(self):

        # Significance thresholds
        self.padj_threshold = 0.05
        self.fold_change_threshold = 1

        # Plot formatting parameters
        self.figure_size = (9, 7)
        self.point_size = 20
        self.point_alpha = 0.7
        self.grid_alpha = 0.3
        self.threshold_line_width = 1
        self.plot_dpi = 300

        # Numerical stability
        self.padj_clip_lower = 1e-300