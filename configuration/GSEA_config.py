# GO GSEA Configuration

class GSEAGOConfig:

    def __init__(self):

        # GSEA analysis parameters
        self.gene_sets = "GO_Biological_Process_2026"
        self.organism = "Mouse"
        self.permutation_num = 1000
        self.min_size = 15
        self.max_size = 500
        self.seed = 42

        # Pathway selection parameters
        self.top_pathways_dotplot = 20
        self.top_pathways_enrichment = 5

        # Numerical stability
        self.fdr_clip_lower = 1e-300

        # Dot plot parameters
        self.dotplot_figure_size = (11, 9)
        self.dotplot_cmap = "viridis"
        self.dotplot_point_size = 100
        self.dotplot_edge_color = "black"
        self.dotplot_line_width = 0.4

        # Reference line parameters
        self.reference_line_style = "--"
        self.reference_line_color = "gray"
        self.reference_line_width = 1

        # Dot plot formatting
        self.x_label_fontsize = 11
        self.y_label_fontsize = 11
        self.title_fontsize = 14
        self.colorbar_fontsize = 10
        self.y_tick_fontsize = 9
        self.x_tick_fontsize = 10

        # Individual enrichment plot formatting
        self.enrichment_title_fontsize = 16

        # Output parameters
        self.plot_dpi = 300