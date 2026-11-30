# KEGG GSEA Configuration

class GSEA_KEGGConfig:

    def __init__(self):

        # GSEA analysis parameters
        self.gene_sets = "KEGG_2019_Mouse"
        self.organism = "Mouse"
        self.permutation_num = 1000
        self.min_size = 15
        self.max_size = 500
        self.seed = 42

        # Target pathway parameters
        self.target_pathways = {
            "JAK_STAT": "JAK-STAT signaling pathway",
            "TGF_beta": "TGF-beta signaling pathway"
        }

        # Pathway selection parameters
        self.top_pathways_dotplot = 20

        # Numerical stability
        self.fdr_clip_lower = 1e-300

        # NES comparison plot parameters
        self.nes_figure_size = (9, 5)
        self.bar_height = 0.5
        self.reference_line_style = "--"
        self.reference_line_width = 1
        self.nes_label_offset = 0.05
        self.nes_label_fontsize = 9

        # Dot plot parameters
        self.dotplot_figure_size = (11, 9)
        self.dotplot_cmap = "viridis"
        self.dotplot_point_size = 100
        self.dotplot_edge_color = "black"
        self.dotplot_line_width = 0.4

        # Dot plot reference line
        self.dotplot_reference_line_style = "--"
        self.dotplot_reference_line_color = "gray"
        self.dotplot_reference_line_width = 1

        # Dot plot formatting
        self.x_label_fontsize = 11
        self.y_label_fontsize = 11
        self.title_fontsize = 14
        self.colorbar_fontsize = 10
        self.y_tick_fontsize = 9
        self.x_tick_fontsize = 10

        # Output parameters
        self.plot_dpi = 300