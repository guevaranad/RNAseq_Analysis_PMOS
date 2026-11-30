# Targeted Gene Expression Configuration

class TGExpressionConfig:

    def __init__(self):

        # Target genes from the paper
        self.target_genes = [
            "Gdf9",
            "Bmp15",
            "Has2",
            "Ptx3",
            "Tnfaip6",
            "Ptgs2",
            "Adamts1"
        ]

        # Original sample columns
        self.sample_columns = [
            "WT_1", "WT_2", "WT_3",
            "KO_1", "KO_2", "KO_3"
        ]

        # Experimental group labels
        self.wt_group = "Il22r+/+"
        self.ko_group = "Il22r-/-"

        # Output folder and filenames
        self.output_folder = "Targeted_Gene_Expression"
        self.results_filename = "Targeted_Gene_Expression_Results.csv"
        self.plot_filename = "Ovulation_Related_Gene_Expression"

        # Figure layout
        self.nrows = 4
        self.ncols = 2
        self.figure_size = (12, 15)
        self.title_fontsize = 16

        # Individual sample points
        self.point_size = 65

        # Group mean lines
        self.mean_line_width = 2
        self.mean_line_halfwidth = 0.18

        # Plot formatting
        self.x_axis_limits = (0.5, 2.5)
        self.grid_line_style = "--"
        self.grid_alpha = 0.3

        # Output parameters
        self.plot_dpi = 300