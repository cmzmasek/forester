// forester -- software libraries and applications
// for evolutionary biology and genomics.
// Copyright (C) 2026 Christian M. Zmasek
// All rights reserved
//
// This program is free software: you can redistribute it and/or modify
// it under the terms of the GNU General Public License as published by
// the Free Software Foundation, either version 3 of the License, or
// (at your option) any later version.
//
// This program is distributed in the hope that it will be useful,
// but WITHOUT ANY WARRANTY; without even the implied warranty of
// MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE. See the
// GNU General Public License for more details.
//
// You should have received a copy of the GNU General Public License
// along with this program. If not, see <https://www.gnu.org/licenses/>.
//
// Contact: czmasek at jcvi dot org

package org.forester.archaeopteryx;

import java.awt.Font;

import org.forester.io.parsers.nhx.NHXParser.TAXONOMY_EXTRACTION;
import org.forester.phylogeny.PhylogenyNode.NH_CONVERSION_SUPPORT_VALUE_STYLE;
import org.forester.phylogeny.data.NodeVisualData;
import org.forester.phylogeny.data.NodeVisualData.NodeFill;
import org.forester.phylogeny.data.NodeVisualData.NodeShape;

/*
 * This is to hold changeable options.
 */
final public class Options {


    public static enum CLADOGRAM_TYPE {
        LINED_UP, NON_LINED_UP;
    }

    public static enum NODE_LABEL_DIRECTION {
        HORIZONTAL, RADIAL;
    }

    /**
     * What to do with a numeric internal node label in a Newick-family file ({@code )100:0.005}), which the
     * parser leaves as a NAME. CROSS-IMPLEMENTATION CONTRACT with Archaeopteryx.js (agreed 2026-09-08):
     * both viewers offer the same three states with the same semantics.
     * <p>
     * AUTO and ALWAYS differ in more than strictness, so do not collapse them: AUTO is all-or-nothing over the
     * whole tree (one real clade name and nothing is promoted), while ALWAYS is per node and unbounded -- it is
     * the only state that handles a MIXED tree, and the only way to promote values outside the recognised
     * support range.
     */
    public static enum CONFIDENCE_FROM_INTERNAL_LABELS {
        AUTO( "Auto (only if they all look like support)" ),
        ALWAYS( "Always (every numeric label)" ),
        NEVER( "Never (keep them as names)" );

        private final String _label;

        CONFIDENCE_FROM_INTERNAL_LABELS( final String label ) {
            _label = label;
        }

        @Override
        public String toString() {
            return _label;
        }
    }

    /** The umbrella "time axis" mode for a time tree: OFF, a colored GEOLOGIC (ICS chronostratigraphic) axis, or --
     *  future -- numeric-My / calendar-date. */
    public static enum TIME_AXIS_TYPE {
        NONE( "Off" ), GEOLOGIC( "Geologic (ICS)" ), CALENDAR( "Calendar (dates)" );

        private final String _label;

        TIME_AXIS_TYPE( final String label ) {
            _label = label;
        }

        @Override
        public String toString() {
            return _label;
        }
    }

    // The color of the Search-B / secondary highlight (found + selected nodes). Search A stays red and "in both"
    // stays teal; this picks B's neon hue. The chosen hue is used (brightened) in both the Light and Dark themes.
    public static enum FOUND_COLOR {
        ELECTRIC_VIOLET( "Electric Violet" ),
        NEON_MAGENTA( "Neon Magenta" ),
        EMERALD_GREEN( "Emerald Green" );

        private final String _label;

        FOUND_COLOR( final String label ) {
            _label = label;
        }

        @Override
        public String toString() {
            return _label;
        }
    }

    public static enum PHYLOGENY_GRAPHICS_TYPE {
        CIRCULAR, EURO_STYLE, RECTANGULAR, ROUNDED, TRIANGULAR, UNROOTED;
    }

    // Where the root of a rectangular-family tree sits, i.e. the drawing orientation. ROOT_LEFT is the
    // classic horizontal layout (tips to the right); ROOT_TOP / ROOT_BOTTOM are the 90-degree vertical
    // orientations (root at top/bottom, tips along the bottom/top) for dendrogram-over-columns figures.
    // A no-op for the radial CIRCULAR/UNROOTED layouts.
    static enum TREE_ORIENTATION {
        ROOT_LEFT("Root at Left"),
        ROOT_TOP("Root at Top"),
        ROOT_BOTTOM("Root at Bottom");

        private final String _name;

        private TREE_ORIENTATION(final String name) {
            _name = name;
        }

        @Override
        public String toString() {
            return _name;
        }
    }

    /** The angle of the external-node (tip) labels in a vertical (root-top/bottom) orientation. */
    static enum TIP_LABEL_DIRECTION {
        AUTO("Auto (fit)"),
        HORIZONTAL("Horizontal (0°)"),
        ANGLED("Diagonal (45°)"),
        VERTICAL("Vertical (90°)");

        private final String _name;

        private TIP_LABEL_DIRECTION(final String name) {
            _name = name;
        }

        @Override
        public String toString() {
            return _name;
        }
    }

    static enum PHYLOGENY_DISPLAY_TYPE {
        CLADOGRAM,
        ALIGNED_PHYLOGRAM,
        UNALIGNED_PHYLOGRAM
    }

    static enum OVERVIEW_PLACEMENT_TYPE {
        LOWER_LEFT("lower left"),
        LOWER_RIGHT("lower right"),
        UPPER_LEFT("upper left"),
        UPPER_RIGHT("upper right");

        private final String _name;

        private OVERVIEW_PLACEMENT_TYPE(final String name) {
            _name = name;
        }

        @Override
        public String toString() {
            return _name;
        }

    }

    // How branch support (confidence) at internal nodes is drawn as a node symbol. Monochrome by
    // design (uses the branch color) so the color channel stays free for clade/taxonomy identity.
    static enum SUPPORT_VISUALIZATION {
        NONE("none"),
        // "support dots" is the JS's name for the same mark (Christian, 2026-11-05); the constant stays, saved
        // preferences name it
        THRESHOLD_MARKS("support dots"),
        SIZE_SCALED("size-scaled dots"),
        COLOR_BRANCHES("branch color");

        private final String _name;

        private SUPPORT_VISUALIZATION(final String name) {
            _name = name;
        }

        @Override
        public String toString() {
            return _name;
        }
    }

    /** How the node-age (HPD) overlay is drawn on a dated phylogram: a flat BAR (the FigTree standard) or a SPINDLE
     *  (a tapered shape peaking at the point estimate, so the position of the estimate within its 95% HPD is visible). */
    static enum NODE_AGE_SHAPE {
        BAR("Bar"),
        SPINDLE("Spindle");

        private final String _name;

        private NODE_AGE_SHAPE(final String name) {
            _name = name;
        }

        @Override
        public String toString() {
            return _name;
        }
    }

    /** How protein-domain names are labelled: not at all, centred on each domain box, or gathered into a single
     *  draggable legend (which lists only the domains passing the current E-value cutoff). */
    static enum DOMAIN_LABEL_MODE {
        NONE("No labels"),
        ON_DOMAINS("Labels on domains"),
        LEGEND("Legend");

        private final String _name;

        private DOMAIN_LABEL_MODE(final String name) {
            _name = name;
        }

        @Override
        public String toString() {
            return _name;
        }
    }

    // The "Min. confidence shown" display filter is a FRACTION (0..1) of each tree's detected support scale,
    // not an absolute value -- so one setting behaves correctly whatever the scale (0-1 posteriors, 0-100
    // bootstrap, 0-1000). The effective cutoff is fraction * confidenceScaleMaxFor(tree). Default 0.5 hides
    // support below half-scale (0.5 / 50 / 500), preserving the classic "hide weak support" declutter while
    // no longer silently dropping every value on a non-percentage tree (the old fixed 50 did). 0 shows all.
    static final double MIN_CONFIDENCE_FRACTION_DEFAULT = 0.5;
    // Default cutoff for THRESHOLD_MARKS, as a fraction (0..1) of the support scale -- 0.95 marks
    // the conventional "well-supported" node (>=95% bootstrap or >=0.95 posterior probability).
    static final double SUPPORT_THRESHOLD_DEFAULT = 0.95;
    private boolean _abbreviate_scientific_names;
    private boolean _allow_errors_in_distance_to_parent;
    private boolean _antialias_export;
    private Font _base_font;
    private CLADOGRAM_TYPE _cladogram_type;
    private boolean _color_labels_same_as_parent_branch;
    private NodeVisualData.NodeFill _default_node_fill;
    private NodeVisualData.NodeShape _default_node_shape;
    private short _default_node_shape_size;
    private boolean _editable;
    private boolean _graphics_export_visible_only;
    private CONFIDENCE_FROM_INTERNAL_LABELS _confidence_from_internal_labels;
    private boolean _inverse_search_result;
    private boolean _show_only_matches;
    private boolean _match_whole_terms_only;
    private boolean _search_with_regex;
    private double _min_confidence_fraction;
    private SUPPORT_VISUALIZATION _support_visualization;
    private NODE_AGE_SHAPE _node_age_shape;
    private double _support_threshold;
    private int _support_dot_size;
    private NH_CONVERSION_SUPPORT_VALUE_STYLE _nh_conversion_support_value_style;
    private boolean _nh_parsing_replace_underscores;
    private int _raster_export_scale;
    private boolean _transparent_export_background;
    private boolean _graphics_export_white_background;
    // "Export at a fixed figure size": when on, every graphics export renders at EXACTLY this physical/pixel size
    // (see ExportSizeSpec), instead of the on-screen size. Off by default -- exports stay WYSIWYG.
    private boolean _export_use_fixed_size;
    private ExportSizeSpec.Unit _export_size_unit;
    private double _export_width;
    private double _export_height;
    private int _export_dpi;
    private NODE_LABEL_DIRECTION _node_label_direction;
    private FOUND_COLOR          _found_color;
    private short _number_of_digits_after_comma_for_confidence_values;
    private OVERVIEW_PLACEMENT_TYPE _ov_placement;
    private PHYLOGENY_GRAPHICS_TYPE _phylogeny_graphics_type;
    // The persisted DEFAULT P/A/C tree shape (phylogram / aligned phylogram / cladogram). Unlike the per-tab
    // display type (ControlPanel._tree_display_types), this is a single global preference: a user's last P/A/C
    // click writes it here, it persists, and the load-time auto-detect opens each branch-length tree in it.
    private PHYLOGENY_DISPLAY_TYPE _phylogeny_display_type;
    private TREE_ORIENTATION _tree_orientation;
    private TIP_LABEL_DIRECTION _tip_label_direction;
    // The default categorical palette for "Color by property". Held here (not just per TreePanel) so the last
    // palette the user chose becomes the default for new tabs/sessions and can be persisted (see GuiPreferences).
    private String _color_palette_name;
    private boolean _export_black_and_white;
    private float _pdf_line_width;
    private boolean _search_case_sensitive;
    private boolean _show_confidence_stddev;
    private boolean _show_mad_confidence;
    private boolean _show_default_node_shapes_for_marked_nodes;
    private boolean _show_default_node_shapes_external;
    private boolean _show_default_node_shapes_internal;
    private boolean _internal_labels_above_branch;
    private boolean _use_italic_scientific_names;
    private boolean _outline_fonts_in_vector_export;
    private DOMAIN_LABEL_MODE _domain_label_mode;
    private boolean _show_domain_glow;
    // Clustergram layout: in a vertical (root-top/bottom) orientation with annotation columns, draw the tip labels
    // BELOW the columns (at the bottom) instead of between the tree and the columns, so the dendrogram sits directly
    // on the tip-aligned grid. Display-only; no-op in the horizontal orientation / without annotation columns.
    private boolean _tip_labels_below_columns;
    // The shared legend's default corner -- top right -- is exactly where a root-left tree puts its top tips, and its
    // annotation-column headers. Reserve a COLUMN for it at the right instead of letting it float over them, so the
    // window shows what a rendered figure (aptx_render, and File > Save/Export as PDF) has always shown. Drag a
    // legend anywhere and it gives the column back: only a legend still at its default corner claims one.
    private boolean _reserve_legend_column;
    private boolean _show_overview;
    private boolean _show_scale;
    private boolean _show_scale_grid;
    private boolean _show_scale_axis;
    private boolean _show_hpd_bars;
    private boolean _show_fossil_range_bars;
    private boolean _show_zebra_stripes;
    private boolean _show_tip_images;
    // auto-apply the best Color-by candidate to a newly opened tree (JS parity: "a tree opens already colored")
    private boolean _auto_color_new_trees;
    private int     _tip_image_size;
    // Diagnostic paint-time readout in the top-right corner. Off in a fresh install, screen only, never
    // exported, and PERSISTED: the default is about what ships, not about forcing it off at every launch, so a
    // user who switched it on keeps it. A test that asserts the default must therefore ask a fresh Options, not
    // a loaded one -- reading the live value tests the user's settings file, not the shipped default.
    private boolean _show_fps;
    // The share of a rectangular view's width the TREE is guaranteed, before the tracks beside it get any
    // (LayoutWidthBudget). Global, like the base font: it is a preference about how a figure is proportioned.
    private double  _tree_width_share;
    // NOTE: whether the alignment is SHOWN is per-tab (DisplayOption.SHOW_MSA on each TreePanel), not here --
    // two tabs can differ. These are the alignment's global appearance settings, which they share.
    private int     _msa_column_width;
    private boolean _show_msa_conservation;
    private MsaConservation.Measure _msa_conservation_measure;
    private boolean _break_long_branches;
    private boolean _show_internal_taxonomy_key;
    private boolean _reverse_tip_order;
    private boolean _bold_found_labels;
    private boolean _dim_non_matches;
    private boolean _pulse_found_nodes;
    private boolean _check_for_updates_at_launch;
    private boolean _show_tree_name;
    private TAXONOMY_EXTRACTION _taxonomy_extraction;
    private boolean _parse_beast_style_extended_nexus_tags;

    private boolean _search_properties;
    private float _default_branch_width;

    private Options() {
        init();
    }


    public void setDefaultBranchWidth(final float default_branch_width) {
        _default_branch_width = default_branch_width;

    }

    public float getDefaultBranchWidth() {
        return _default_branch_width;
    }

    public boolean isAllowErrorsInDistanceToParent() {
        return _allow_errors_in_distance_to_parent;
    }

    public final DOMAIN_LABEL_MODE getDomainLabelMode() {
        return _domain_label_mode;
    }

    /** Public convenience for the domain renderer (a different package, so it cannot see the package-private
     *  {@link DOMAIN_LABEL_MODE}): true iff domain names are drawn centred on each domain box. */
    public final boolean isDomainLabelsOnDomains() {
        return _domain_label_mode == DOMAIN_LABEL_MODE.ON_DOMAINS;
    }

    public final boolean isShowDomainGlow() {
        return _show_domain_glow;
    }

    final boolean isTipLabelsBelowColumns() {
        return _tip_labels_below_columns;
    }

    final boolean isReserveLegendColumn() {
        return _reserve_legend_column;
    }

    final void setReserveLegendColumn( final boolean reserve_legend_column ) {
        _reserve_legend_column = reserve_legend_column;
    }

    final void setTipLabelsBelowColumns(final boolean tip_labels_below_columns) {
        _tip_labels_below_columns = tip_labels_below_columns;
    }

    public final void setAllowErrorsInDistanceToParent(final boolean allow_errors_in_distance_to_parent) {
        _allow_errors_in_distance_to_parent = allow_errors_in_distance_to_parent;
    }

    public void setColorLabelsSameAsParentBranch(final boolean color_labels_same_as_parent_branch) {
        _color_labels_same_as_parent_branch = color_labels_same_as_parent_branch;
    }

    public void setDomainLabelMode(final DOMAIN_LABEL_MODE domain_label_mode) {
        _domain_label_mode = domain_label_mode;
    }

    public void setShowDomainGlow(final boolean show_domain_glow) {
        _show_domain_glow = show_domain_glow;
    }

    final private void init() {
        _default_node_shape = NodeShape.CIRCLE;
        // GRADIENT was retired as a user-selectable node fill, so do not default to it.
        _default_node_fill = NodeFill.SOLID;
        _default_node_shape_size = AptxConstants.DEFAULT_NODE_SHAPE_SIZE_DEFAULT;
        _confidence_from_internal_labels = CONFIDENCE_FROM_INTERNAL_LABELS.AUTO;
        _show_scale = false;
        _show_scale_grid = false;
        _show_scale_axis = false;
        _show_hpd_bars = false;
        _show_fossil_range_bars = false;
        _show_zebra_stripes = false;
        _show_tip_images = false;
        _auto_color_new_trees = true;
        _tip_image_size = AptxConstants.TIP_IMAGE_SIZE_DEFAULT;
        _show_fps = false;
        _tree_width_share = AptxConstants.TREE_WIDTH_SHARE_DEFAULT;
        _msa_column_width = AptxConstants.MSA_COLUMN_WIDTH_DEFAULT;
        // On by default, so an alignment arrives with its conservation profile the way Jalview shows one; it costs
        // nothing when no alignment is displayed, and it is a persisted preference so switching it off sticks.
        _show_msa_conservation = true;
        _msa_conservation_measure = MsaConservation.Measure.IDENTITY;
        _break_long_branches = false;
        _show_internal_taxonomy_key = false;
        _reverse_tip_order = false;
        _bold_found_labels = false;
        _dim_non_matches = true;   // on by default: fade non-matching labels/numbers so search hits stand out
        _pulse_found_nodes = true; // on by default: a gentle halo pulse around found/selected nodes
        // OPT-IN: off unless the user turns it on. The program has no server of its own, and asking a public
        // web site about itself at every launch is not something to do to a user who never asked for it.
        _check_for_updates_at_launch = false;
        _show_tree_name = true; // show the tree's name in the lower-left of the canvas by default
        _antialias_export = true;
        _graphics_export_visible_only = false;
        _editable = true;
        _allow_errors_in_distance_to_parent = false;
        _show_default_node_shapes_internal = false;
        // Publication-style default: internal-node labels (e.g. clade names from "Annotate Clades by
        // Rank") sit to the LEFT of the node, right-aligned, on top of the incoming branch -- where the
        // space is usually empty -- rather than to the right, where the node's own subtree fans out.
        _internal_labels_above_branch = true;
        // Publication convention: scientific (Latin) taxonomic names are set in italics (e.g. Homo
        // sapiens). On by default for figure-ready output; only the scientific-name run is italicized,
        // not the taxonomy code, common name or rank.
        _use_italic_scientific_names = true;
        // SVG/EPS export (VectorGraphics2D) embeds no fonts, so by default all text is rendered as glyph
        // outlines to stop viewers substituting the bundled font (EPS -> Times serif, SVG -> generic
        // sans). Turn off to keep selectable/searchable text at the risk of viewer font substitution.
        _outline_fonts_in_vector_export = true;
        _show_default_node_shapes_external = false;
        _show_default_node_shapes_for_marked_nodes = false;
        _parse_beast_style_extended_nexus_tags = true;
        _min_confidence_fraction = MIN_CONFIDENCE_FRACTION_DEFAULT;
        _support_visualization = SUPPORT_VISUALIZATION.NONE;
        _node_age_shape = NODE_AGE_SHAPE.BAR;
        _support_threshold = SUPPORT_THRESHOLD_DEFAULT;
        _support_dot_size = AptxConstants.SUPPORT_DOT_SIZE_DEFAULT;
        _export_black_and_white = false;
        _phylogeny_graphics_type = PHYLOGENY_GRAPHICS_TYPE.RECTANGULAR;
        _phylogeny_display_type = PHYLOGENY_DISPLAY_TYPE.UNALIGNED_PHYLOGRAM;
        _tree_orientation = TREE_ORIENTATION.ROOT_LEFT;
        _tip_label_direction = TIP_LABEL_DIRECTION.VERTICAL;
        _color_palette_name = PropertyColorScheme.DEFAULT_PALETTE_NAME;
        _base_font = new Font(Configuration.getDefaultFontFamilyName(), Font.PLAIN, AptxConstants.DEFAULT_TREE_FONT_SIZE);
        _match_whole_terms_only = false;
        _search_with_regex = false;
        _search_case_sensitive = false;
        _pdf_line_width = AptxConstants.PDF_LINE_WIDTH_DEFAULT;
        _show_overview = true;
        _ov_placement = OVERVIEW_PLACEMENT_TYPE.UPPER_LEFT;
        // RADIAL (Christian, 2026-09-25): along the spoke, labels in the circular layout never overlap (measured 0
        // pairs on every tree tried) and in unrooted overlap half as often as lying flat; the rectangular layouts
        // ignore this option. The L button / Alt+W still flips it, and a saved preference wins over this default.
        _node_label_direction = NODE_LABEL_DIRECTION.RADIAL;
        _found_color = FOUND_COLOR.ELECTRIC_VIOLET;
        _inverse_search_result = false;
        _show_only_matches = false;
        _number_of_digits_after_comma_for_confidence_values = AptxConstants.NUMBER_OF_DIGITS_AFTER_COMMA_FOR_CONFIDENCE_VALUES_DEFAULT;
        _nh_parsing_replace_underscores = false;
        // Raster (PNG/JPG/TIFF/...) export multiplier: the figure is re-rendered onto an N-times-larger
        // canvas for crisp, publication-DPI output (a true re-render, not pixel doubling). Defaults to 4
        // so exports look print-ready out of the box; AptxUtil caps the effective scale for very large
        // figures so it can't blow up memory. Transparent background applies to PNG only.
        _raster_export_scale = 4;
        _transparent_export_background = false;
        // Default ON: image exports (raster, clipboard, AND vector SVG/EPS/PDF) render with the LIGHT theme
        // (white background, dark labels) regardless of the on-screen theme, so a dark-theme figure is
        // document-ready -- no dark box, and not light-on-white/invisible. Off = WYSIWYG. See ExportTheme.
        // Overridden by transparent-PNG.
        _graphics_export_white_background = true;
        // "Export at a fixed size": off by default (exports stay WYSIWYG at the on-screen size). The defaults are
        // sensible journal-figure values -- a double-column width at 300 DPI -- so turning it on is immediately useful.
        _export_use_fixed_size = false;
        _export_size_unit = ExportSizeSpec.Unit.MILLIMETERS;
        _export_width = AptxConstants.EXPORT_SIZE_WIDTH_MM_DEFAULT;
        _export_height = AptxConstants.EXPORT_SIZE_HEIGHT_MM_DEFAULT;
        _export_dpi = AptxConstants.EXPORT_SIZE_DPI_DEFAULT;
        _taxonomy_extraction = TAXONOMY_EXTRACTION.NO;
        _cladogram_type = AptxConstants.CLADOGRAM_TYPE_DEFAULT;
        _domain_label_mode = DOMAIN_LABEL_MODE.ON_DOMAINS;
        _show_domain_glow = false;
        _tip_labels_below_columns = false;
        _reserve_legend_column = true; // the window agrees with the figure; turn it off to give the tree the width
        setAbbreviateScientificTaxonNames(false);
        _color_labels_same_as_parent_branch = false;
        _show_confidence_stddev = false;
        _show_mad_confidence = false;
        // Christian, 2026-09-23: support values are DATA, and NONE dropped them silently on every Newick
        // and Nexus save. Brackets is also what Archaeopteryx.js writes by default, so the same tree saved
        // by the two programs now matches, and the phyloXML <-> Nexus round trips are lossless as saved.
        _nh_conversion_support_value_style = NH_CONVERSION_SUPPORT_VALUE_STYLE.IN_SQUARE_BRACKETS;
        _search_properties = true;
        _default_branch_width = 1.5f; // a touch bolder than a hairline -> a more solid, publication-ready line
    }

    final Font getBaseFont() {
        return _base_font;
    }

    final CLADOGRAM_TYPE getCladogramType() {
        return _cladogram_type;
    }

    final NodeFill getDefaultNodeFill() {
        return _default_node_fill;
    }

    final NodeShape getDefaultNodeShape() {
        return _default_node_shape;
    }

    final short getDefaultNodeShapeSize() {
        return _default_node_shape_size;
    }

    final double getMinConfidenceFraction() {
        return _min_confidence_fraction;
    }

    final SUPPORT_VISUALIZATION getSupportVisualization() {
        return _support_visualization;
    }

    final NODE_AGE_SHAPE getNodeAgeShape() {
        return _node_age_shape;
    }

    final void setNodeAgeShape(final NODE_AGE_SHAPE node_age_shape) {
        _node_age_shape = node_age_shape;
    }

    final double getSupportThreshold() {
        return _support_threshold;
    }

    /** The diameter, in px, of a support dot (THRESHOLD_MARKS); the size-scaled dots ignore it. */
    final int getSupportDotSize() {
        return _support_dot_size;
    }

    NH_CONVERSION_SUPPORT_VALUE_STYLE getNhConversionSupportValueStyle() {
        return _nh_conversion_support_value_style;
    }

    final NODE_LABEL_DIRECTION getNodeLabelDirection() {
        return _node_label_direction;
    }

    final FOUND_COLOR getFoundColor() {
        return _found_color;
    }

    final short getNumberOfDigitsAfterCommaForConfidenceValues() {
        return _number_of_digits_after_comma_for_confidence_values;
    }

    final OVERVIEW_PLACEMENT_TYPE getOvPlacement() {
        return _ov_placement;
    }

    final PHYLOGENY_GRAPHICS_TYPE getPhylogenyGraphicsType() {
        return _phylogeny_graphics_type;
    }

    final PHYLOGENY_DISPLAY_TYPE getPhylogenyDisplayType() {
        return _phylogeny_display_type;
    }

    final TREE_ORIENTATION getTreeOrientation() {
        return _tree_orientation;
    }

    final TIP_LABEL_DIRECTION getTipLabelDirection() {
        return _tip_label_direction;
    }

    /** The default categorical palette for "Color by property" (see {@link PropertyColorScheme#paletteNames()}). */
    final String getColorPaletteName() {
        return _color_palette_name;
    }

    final void setColorPaletteName(final String color_palette_name) {
        _color_palette_name = color_palette_name;
    }

    final float getPdfLineWidth() {
        return _pdf_line_width;
    }

    final TAXONOMY_EXTRACTION getTaxonomyExtraction() {
        return _taxonomy_extraction;
    }

    final boolean isAbbreviateScientificTaxonNames() {
        return _abbreviate_scientific_names;
    }

    final boolean isAntialiasExport() {
        return _antialias_export;
    }

    final boolean isColorLabelsSameAsParentBranch() {
        return _color_labels_same_as_parent_branch;
    }

    final boolean isEditable() {
        return _editable;
    }

    /** Test hook: whether the tree may be edited (the node menu's editing entries exist only then). Not a user
     *  setting -- it comes from the Configuration -- so Reset to Defaults does not touch it (N/A, checked). */
    final void setEditableForTest(final boolean editable) {
        _editable = editable;
    }

    final boolean isGraphicsExportVisibleOnly() {
        return _graphics_export_visible_only;
    }

    final CONFIDENCE_FROM_INTERNAL_LABELS getConfidenceFromInternalLabels() {
        return _confidence_from_internal_labels;
    }

    /** Show Only Matches: the search as a filter (the checkbox under the search options). */
    final boolean isShowOnlyMatches() {
        return _show_only_matches;
    }

    final void setShowOnlyMatches(final boolean show_only_matches) {
        _show_only_matches = show_only_matches;
    }

    final boolean isInverseSearchResult() {
        return _inverse_search_result;
    }

    public boolean isSearchProperties() {
        return _search_properties;
    }


    public void setSearchProperties(final boolean search_properties) {
        _search_properties = search_properties;
    }

    final boolean isMatchWholeTermsOnly() {
        return _match_whole_terms_only;
    }

    final boolean isExportBlackAndWhite() {
        return _export_black_and_white;
    }

    final boolean isReplaceUnderscoresInNhParsing() {
        return _nh_parsing_replace_underscores;
    }

    final int getRasterExportScale() {
        return (_raster_export_scale < 1) ? 1 : _raster_export_scale;
    }

    final void setRasterExportScale(final int raster_export_scale) {
        _raster_export_scale = raster_export_scale;
    }

    final boolean isTransparentExportBackground() {
        return _transparent_export_background;
    }

    final boolean isGraphicsExportWhiteBackground() {
        return _graphics_export_white_background;
    }

    final void setGraphicsExportWhiteBackground(final boolean graphics_export_white_background) {
        _graphics_export_white_background = graphics_export_white_background;
    }

    final void setTransparentExportBackground(final boolean transparent_export_background) {
        _transparent_export_background = transparent_export_background;
    }

    final boolean isExportUseFixedSize() {
        return _export_use_fixed_size;
    }

    final void setExportUseFixedSize(final boolean export_use_fixed_size) {
        _export_use_fixed_size = export_use_fixed_size;
    }

    final ExportSizeSpec.Unit getExportSizeUnit() {
        return _export_size_unit;
    }

    final void setExportSizeUnit(final ExportSizeSpec.Unit export_size_unit) {
        _export_size_unit = export_size_unit;
    }

    final double getExportWidth() {
        return _export_width;
    }

    final void setExportWidth(final double export_width) {
        _export_width = export_width;
    }

    final double getExportHeight() {
        return _export_height;
    }

    final void setExportHeight(final double export_height) {
        _export_height = export_height;
    }

    final int getExportDpi() {
        return _export_dpi;
    }

    final void setExportDpi(final int export_dpi) {
        _export_dpi = export_dpi;
    }

    /** The resolved fixed export size (unit + width/height + DPI) as a pure {@link ExportSizeSpec}. */
    final ExportSizeSpec exportSizeSpec() {
        return new ExportSizeSpec( _export_size_unit, _export_width, _export_height, _export_dpi );
    }

    final boolean isSearchCaseSensitive() {
        return _search_case_sensitive;
    }

    final boolean isSearchWithRegex() {
        return _search_with_regex;
    }

    boolean isShowConfidenceStddev() {
        return _show_confidence_stddev;
    }

    boolean isShowMadConfidence() {
        return _show_mad_confidence;
    }

    void setShowMadConfidence(final boolean show_mad_confidence) {
        _show_mad_confidence = show_mad_confidence;
    }

    boolean isShowDefaultNodeShapesExternal() {
        return _show_default_node_shapes_external;
    }

    boolean isShowDefaultNodeShapesForMarkedNodes() {
        return _show_default_node_shapes_for_marked_nodes;
    }

    boolean isShowDefaultNodeShapesInternal() {
        return _show_default_node_shapes_internal;
    }

    boolean isInternalLabelsAboveBranch() {
        return _internal_labels_above_branch;
    }

    boolean isUseItalicScientificNames() {
        return _use_italic_scientific_names;
    }

    boolean isOutlineFontsInVectorExport() {
        return _outline_fonts_in_vector_export;
    }

    final boolean isShowOverview() {
        return _show_overview;
    }

    final boolean isShowScale() {
        return _show_scale;
    }

    final boolean isShowTreeName() {
        return _show_tree_name;
    }

    final void setShowTreeName(final boolean show_tree_name) {
        _show_tree_name = show_tree_name;
    }

    final boolean isShowScaleGrid() {
        return _show_scale_grid;
    }

    final void setShowScaleGrid(final boolean show_scale_grid) {
        _show_scale_grid = show_scale_grid;
    }

    final boolean isShowScaleAxis() {
        return _show_scale_axis;
    }

    final void setShowScaleAxis(final boolean show_scale_axis) {
        _show_scale_axis = show_scale_axis;
    }

    final boolean isShowHpdBars() {
        return _show_hpd_bars;
    }

    final void setShowHpdBars(final boolean show_hpd_bars) {
        _show_hpd_bars = show_hpd_bars;
    }

    final boolean isShowFossilRangeBars() {
        return _show_fossil_range_bars;
    }

    final void setShowFossilRangeBars(final boolean show_fossil_range_bars) {
        _show_fossil_range_bars = show_fossil_range_bars;
    }

    final boolean isShowTipImages() {
        return _show_tip_images;
    }

    final boolean isAutoColorNewTrees() {
        return _auto_color_new_trees;
    }

    final void setAutoColorNewTrees(final boolean auto_color_new_trees) {
        _auto_color_new_trees = auto_color_new_trees;
    }

    final void setShowTipImages(final boolean show_tip_images) {
        _show_tip_images = show_tip_images;
    }

    final int getTipImageSize() {
        return _tip_image_size;
    }

    final void setTipImageSize(final int tip_image_size) {
        _tip_image_size = tip_image_size;
    }

    /** Whether the diagnostic paint-time / FPS readout is drawn (screen only; never in an export). */
    final boolean isShowFps() {
        return _show_fps;
    }

    final void setShowFps(final boolean show_fps) {
        _show_fps = show_fps;
    }

    /** The share of the width the tree keeps before the tracks beside it are given any; always within
     *  [{@link AptxConstants#TREE_WIDTH_SHARE_MIN}, {@link AptxConstants#TREE_WIDTH_SHARE_MAX}]. */
    final double getTreeWidthShare() {
        return _tree_width_share;
    }

    /** Clamped, so neither a stale preferences file nor a caller can hand the tree a share that squeezes it to a
     *  line -- which is the whole point of having a share at all. */
    final void setTreeWidthShare(final double share) {
        _tree_width_share = Math.min(AptxConstants.TREE_WIDTH_SHARE_MAX,
                Math.max(AptxConstants.TREE_WIDTH_SHARE_MIN, share));
    }

    final int getMsaColumnWidth() {
        return _msa_column_width;
    }

    final boolean isShowMsaConservation() {
        return _show_msa_conservation;
    }

    final void setShowMsaConservation(final boolean show) {
        _show_msa_conservation = show;
    }

    final MsaConservation.Measure getMsaConservationMeasure() {
        return _msa_conservation_measure;
    }

    final void setMsaConservationMeasure(final MsaConservation.Measure measure) {
        _msa_conservation_measure = measure;
    }

    final void setMsaColumnWidth(final int msa_column_width) {
        _msa_column_width = msa_column_width;
    }

    final boolean isShowZebraStripes() {
        return _show_zebra_stripes;
    }

    final void setShowZebraStripes(final boolean show_zebra_stripes) {
        _show_zebra_stripes = show_zebra_stripes;
    }

    final boolean isBreakLongBranches() {
        return _break_long_branches;
    }

    final void setBreakLongBranches(final boolean break_long_branches) {
        _break_long_branches = break_long_branches;
    }

    final boolean isShowInternalTaxonomyKey() {
        return _show_internal_taxonomy_key;
    }

    final void setShowInternalTaxonomyKey(final boolean show_internal_taxonomy_key) {
        _show_internal_taxonomy_key = show_internal_taxonomy_key;
    }

    final boolean isReverseTipOrder() {
        return _reverse_tip_order;
    }

    final void setReverseTipOrder(final boolean reverse_tip_order) {
        _reverse_tip_order = reverse_tip_order;
    }

    final boolean isBoldFoundLabels() {
        return _bold_found_labels;
    }

    final void setBoldFoundLabels(final boolean bold_found_labels) {
        _bold_found_labels = bold_found_labels;
    }

    final boolean isDimNonMatches() {
        return _dim_non_matches;
    }

    final void setDimNonMatches(final boolean dim_non_matches) {
        _dim_non_matches = dim_non_matches;
    }

    final boolean isPulseFoundNodes() {
        return _pulse_found_nodes;
    }

    /** Whether to ask the Archaeopteryx home page (once, silently) for a newer release at launch. */
    final boolean isCheckForUpdatesAtLaunch() {
        return _check_for_updates_at_launch;
    }

    final void setCheckForUpdatesAtLaunch( final boolean check ) {
        _check_for_updates_at_launch = check;
    }

    final void setPulseFoundNodes(final boolean pulse_found_nodes) {
        _pulse_found_nodes = pulse_found_nodes;
    }

    final void setAbbreviateScientificTaxonNames(final boolean abbreviate_scientific_names) {
        _abbreviate_scientific_names = abbreviate_scientific_names;
    }

    final void setAntialiasExport(final boolean antialias_export) {
        _antialias_export = antialias_export;
    }

    final void setBaseFont(final Font base_font) {
        _base_font = base_font;
    }

    final void setCladogramType(final CLADOGRAM_TYPE cladogram_type) {
        _cladogram_type = cladogram_type;
    }

    final void setDefaultNodeFill(final NodeFill default_node_fill) {
        _default_node_fill = default_node_fill;
    }

    final void setDefaultNodeShape(final NodeShape default_node_shape) {
        _default_node_shape = default_node_shape;
    }

    final void setDefaultNodeShapeSize(final short default_node_shape_size) {
        _default_node_shape_size = default_node_shape_size;
    }

    final void setGraphicsExportVisibleOnly(final boolean graphics_export_visible_only) {
        _graphics_export_visible_only = graphics_export_visible_only;
    }

    final void setConfidenceFromInternalLabels(final CONFIDENCE_FROM_INTERNAL_LABELS policy) {
        _confidence_from_internal_labels = policy;
    }

    final void setInverseSearchResult(final boolean inverse_search_result) {
        _inverse_search_result = inverse_search_result;
    }

    final void setMatchWholeTermsOnly(final boolean search_whole_words_only) {
        _match_whole_terms_only = search_whole_words_only;
    }

    final void setMinConfidenceFraction(final double min_confidence_fraction) {
        _min_confidence_fraction = min_confidence_fraction;
    }

    final void setSupportVisualization(final SUPPORT_VISUALIZATION support_visualization) {
        _support_visualization = support_visualization;
    }

    final void setSupportThreshold(final double support_threshold) {
        _support_threshold = support_threshold;
    }

    final void setSupportDotSize(final int support_dot_size) {
        _support_dot_size = support_dot_size;
    }

    void setNhConversionSupportValueStyle(final NH_CONVERSION_SUPPORT_VALUE_STYLE nh_conversion_support_value_style) {
        _nh_conversion_support_value_style = nh_conversion_support_value_style;
    }

    final void setNodeLabelDirection(final NODE_LABEL_DIRECTION node_label_direction) {
        _node_label_direction = node_label_direction;
    }

    final void setFoundColor(final FOUND_COLOR found_color) {
        _found_color = found_color;
    }

    final void setOvPlacement(final OVERVIEW_PLACEMENT_TYPE ov_placement) {
        _ov_placement = ov_placement;
    }

    final void setPhylogenyGraphicsType(final PHYLOGENY_GRAPHICS_TYPE phylogeny_graphics_type) {
        _phylogeny_graphics_type = phylogeny_graphics_type;
    }

    final void setPhylogenyDisplayType(final PHYLOGENY_DISPLAY_TYPE phylogeny_display_type) {
        _phylogeny_display_type = phylogeny_display_type;
    }

    final void setTreeOrientation(final TREE_ORIENTATION tree_orientation) {
        _tree_orientation = tree_orientation;
    }

    final void setTipLabelDirection(final TIP_LABEL_DIRECTION tip_label_direction) {
        _tip_label_direction = tip_label_direction;
    }

    final void setExportBlackAndWhite(final boolean export_black_and_white) {
        _export_black_and_white = export_black_and_white;
    }

    final void setPdfLineWidth(final float pdf_line_width) {
        _pdf_line_width = pdf_line_width;
    }

    final void setReplaceUnderscoresInNhParsing(final boolean nh_parsing_replace_underscores) {
        _nh_parsing_replace_underscores = nh_parsing_replace_underscores;
    }

    final void setSearchCaseSensitive(final boolean search_case_sensitive) {
        _search_case_sensitive = search_case_sensitive;
    }

    final void setSearchWithRegex(final boolean search_with_regex) {
        _search_with_regex = search_with_regex;
    }

    void setShowConfidenceStddev(final boolean show_confidence_stddev) {
        _show_confidence_stddev = show_confidence_stddev;
    }

    void setShowDefaultNodeShapesExternal(final boolean show_default_node_shapes_external) {
        _show_default_node_shapes_external = show_default_node_shapes_external;
    }

    void setShowDefaultNodeShapesForMarkedNodes(final boolean show_default_node_shapes_for_marked_nodes) {
        _show_default_node_shapes_for_marked_nodes = show_default_node_shapes_for_marked_nodes;
    }

    void setShowDefaultNodeShapesInternal(final boolean show_default_node_shapes_internal) {
        _show_default_node_shapes_internal = show_default_node_shapes_internal;
    }

    void setInternalLabelsAboveBranch(final boolean internal_labels_above_branch) {
        _internal_labels_above_branch = internal_labels_above_branch;
    }

    void setUseItalicScientificNames(final boolean use_italic_scientific_names) {
        _use_italic_scientific_names = use_italic_scientific_names;
    }

    void setOutlineFontsInVectorExport(final boolean outline_fonts_in_vector_export) {
        _outline_fonts_in_vector_export = outline_fonts_in_vector_export;
    }

    final void setShowOverview(final boolean show_overview) {
        _show_overview = show_overview;
    }

    final void setShowScale(final boolean show_scale) {
        _show_scale = show_scale;
    }


    /**
     * Returns a fresh {@code Options} at the built-in defaults ({@link #init()}, backed by
     * {@link AptxConstants} and the {@link DisplayOption} / {@link NodeMenuEntry} enums). Configuration files
     * were removed, so there is nothing to overlay -- {@link Configuration} no longer seeds {@code Options}.
     */
    public final static Options createInstance() {
        return createDefaultInstance();
    }

    /**
     * Resets this (LIVE) Options to the built-in defaults -- exactly the state {@link #createInstance()}
     * produces -- IN PLACE, so every holder of this instance (the MainFrame, and each TreePanel, which
     * caches the reference) sees the reset without a swap. Backs "Reset to Defaults". Display/UI settings
     * only; it does not touch loaded trees.
     */
    void resetToDefaults() {
        init();
    }

    final static Options createDefaultInstance() {
        return new Options();
    }

    final boolean isParseBeastStyleExtendedNexusTags() {
        return _parse_beast_style_extended_nexus_tags;
    }

    final void setParseBeastStyleExtendedNexusTags(final boolean parse_beast_style_extended_nexus_tags) {
        _parse_beast_style_extended_nexus_tags = parse_beast_style_extended_nexus_tags;
    }


}
