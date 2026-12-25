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

import java.awt.Color;
import java.awt.Component;
import java.awt.Dimension;
import java.awt.Container;
import java.awt.Font;
import java.net.URI;
import java.awt.GridLayout;
import java.awt.Window;
import java.awt.event.ActionEvent;
import java.awt.event.ActionListener;
import java.io.BufferedWriter;
import java.io.File;
import java.io.FileWriter;
import java.io.IOException;
import java.io.Writer;
import java.nio.file.Files;
import java.util.ArrayList;
import java.util.Collections;
import java.util.EnumMap;
import java.util.HashMap;
import java.util.List;
import java.util.Locale;
import java.util.Map;
import java.util.Set;
import java.util.SortedSet;
import java.util.WeakHashMap;

import javax.swing.ButtonGroup;
import javax.swing.JCheckBoxMenuItem;
import javax.swing.DefaultListCellRenderer;
import javax.swing.JCheckBox;
import javax.swing.JComboBox;
import javax.swing.JList;
import javax.swing.BorderFactory;
import javax.swing.JDialog;
import javax.swing.BoxLayout;
import javax.swing.JButton;
import javax.swing.JScrollPane;
import javax.swing.JEditorPane;
import javax.swing.JTable;
import javax.swing.JTextArea;
import javax.swing.JTextField;
import javax.swing.event.HyperlinkEvent;
import javax.swing.filechooser.FileNameExtensionFilter;
import javax.swing.JFileChooser;
import javax.swing.JFrame;
import javax.swing.JLabel;
import java.awt.Toolkit;
import java.awt.datatransfer.Clipboard;
import java.awt.event.InputEvent;
import java.awt.event.KeyEvent;
import javax.swing.JMenu;
import javax.swing.Timer;
import javax.swing.KeyStroke;
import javax.swing.JMenuBar;
import javax.swing.JMenuItem;
import javax.swing.JOptionPane;
import javax.swing.JPanel;
import javax.swing.JRadioButton;
import javax.swing.JRadioButtonMenuItem;
import javax.swing.SwingUtilities;
import javax.swing.UIManager;
import javax.swing.filechooser.FileFilter;

import com.formdev.flatlaf.FlatDarkLaf;
import com.formdev.flatlaf.FlatLightLaf;
import com.formdev.flatlaf.util.UIScale;

import org.forester.archaeopteryx.AptxUtil.GraphicsExportType;
import org.forester.archaeopteryx.Options.CLADOGRAM_TYPE;
import org.forester.archaeopteryx.Options.NODE_LABEL_DIRECTION;
import org.forester.archaeopteryx.Options.PHYLOGENY_GRAPHICS_TYPE;
import org.forester.analysis.AncestralTaxonomyInference;
import org.forester.analysis.InternalTaxonomyAudit;
import org.forester.archaeopteryx.tools.AncestralTaxonomyInferrer;
import org.forester.archaeopteryx.tools.LabelDataExtractor;
import org.forester.archaeopteryx.tools.TipDateExtractor;
import org.forester.archaeopteryx.tools.TipDateExtractor.DayMonthOrder;
import org.forester.archaeopteryx.tools.TipDateExtractor.Summary;
import org.forester.archaeopteryx.tools.TipDateExtractor.TipDate;
import org.forester.archaeopteryx.tools.NodeDataExporter;
import org.forester.archaeopteryx.tools.AlignmentImporter;
import org.forester.archaeopteryx.tools.NodeDataImporter;
import org.forester.archaeopteryx.tools.ProcessPool;
import org.forester.archaeopteryx.tools.ProcessRunning;
import org.forester.io.writers.PhylogenyWriter;
import org.forester.phylogeny.Phylogeny;
import org.forester.phylogeny.PhylogenyMethods;
import org.forester.phylogeny.PhylogenyMethods.DESCENDANT_SORT_PRIORITY;
import org.forester.phylogeny.PhylogenyNode;
import org.forester.phylogeny.data.DomainArchitecture;
import org.forester.ws.seqdb.TaxonLineage;
import org.forester.ws.seqdb.TaxonomicLineageService;
import org.forester.phylogeny.PhylogenyNode.NH_CONVERSION_SUPPORT_VALUE_STYLE;
import org.forester.phylogeny.iterators.PhylogenyNodeIterator;
import org.forester.archaeopteryx.tools.TaxonomySpeciesTreeBuilder;
import org.forester.sdi.GSDI;
import org.forester.sdi.GSDIR;
import org.forester.sdi.SDIException;
import org.forester.util.ForesterConstants;
import org.forester.util.ForesterUtil;
import org.forester.util.WindowsUtils;

public abstract class MainFrame extends JPanel implements ActionListener {

    /**
     * Installs the FlatLaf look-and-feel (light or dark) -- the only look-and-feel Archaeopteryx uses. It is
     * pure Java, so it renders identically on macOS, Windows and Linux.
     */
    static void installLookAndFeel(final Configuration.UI ui) {
        try {
            switch (ui) {
                case FLAT_DARK:
                    FlatDarkLaf.setup();
                    break;
                case FLAT_LIGHT:
                default:
                    FlatLightLaf.setup();
                    break;
            }
        }
        catch (final Exception e) {
            ForesterUtil.printWarningMessage(AptxConstants.PRG_NAME,
                    "could not set look and feel [" + ui + "]: " + e.getMessage());
            FlatLightLaf.setup();
        }
        applyGuiFont();
    }

    /**
     * One GUI font for every menu, control and dialog (Christian, 2026-10-27): the look-and-feel's own face --
     * the platform's UI font; Helvetica Neue on his Mac, measured -- at {@link Configuration#getGuiFontSize()},
     * SCALED by FlatLaf's user scale factor ({@code UIScale.scale}): a Windows "make text bigger" setting or a
     * {@code flatlaf.uiScale} property enlarges every font, padding and icon by that factor, and FlatLaf
     * re-derives the factor from this very font on Windows and Linux -- an unscaled 12 would shrink the text
     * back while the chrome stayed large (measured with {@code flatlaf.uiScale=1.5}: fonts 20 after setup, 12
     * after an unscaled put, 18 after a scaled one). FlatLaf derives every component font from its
     * {@code defaultFont}, so this is the one place; nothing else in the application sets a GUI font (the control
     * panel's headers and the node menu's title derive bold from the font they are given). The theme switch
     * ({@link #setDarkMode}) re-installs the look-and-feel, which replaces the look-and-feel's own defaults; the
     * font survives that two ways, either alone enough: {@code UIManager.put} writes a DEVELOPER default, which
     * outlives every {@code setup()}, and this runs again after every setup. {@code GuiFontTest} kills each
     * safeguard on its own: a bare {@code setup()} with no re-apply (the developer default must carry it), and a
     * cleared developer default before {@link #installLookAndFeel} (the re-apply must).
     */
    static void applyGuiFont() {
        final Font base = UIManager.getFont("defaultFont");
        if (base != null) {
            UIManager.put("defaultFont", base.deriveFont(UIScale.scale((float) Configuration.getGuiFontSize())));
        }
    }

    final static NHFilter nhfilter = new NHFilter();
    final static NHXFilter nhxfilter = new NHXFilter();
    final static XMLFilter xmlfilter = new XMLFilter();
    final static JsonFilter jsonfilter = new JsonFilter();
    final static TolFilter tolfilter = new TolFilter();
    final static NexusFilter nexusfilter = new NexusFilter();
    final static PdfFilter pdffilter = new PdfFilter();
    final static GraphicsFileFilter graphicsfilefilter = new GraphicsFileFilter();
    final static DefaultFilter defaultfilter = new DefaultFilter();
    static final String USE_MOUSEWHEEL_SHIFT_TO_ROTATE = "rotate with mousewheel + Shift (or A and S), D toggles between horizontal and radial labels";
    private static final long serialVersionUID = 3655000897845508358L;
    static final String TYPE_MENU_HEADER = "Type";
    // The four rectangular SUB-STYLES (they differ only in how a branch joint is drawn); the rectangular family
    // itself is picked on the control panel's layout row, so calling this one "Rectangular" too would be circular.
    static final String RECTANGULAR_TYPE_CBMI_LABEL = "Square";
    static final String EURO_TYPE_CBMI_LABEL = "Euro Type";
    static final String TRIANGULAR_TYPE_CBMI_LABEL = "Triangular";
    static final String ROUNDED_TYPE_CBMI_LABEL = "Rounded";
    static final String UNROOTED_TYPE_CBMI_LABEL = "Unrooted";
    static final String CIRCULAR_TYPE_CBMI_LABEL = "Circular";
    static final String SEARCH_CASE_SENSITIVE_LABEL = "Match Case";
    static final String INVERSE_SEARCH_RESULT_LABEL = "Inverse";
    static final String SHOW_ONLY_MATCHES_LABEL = "Show Only Matches";
    static final String DISPLAY_SCALE_LABEL = "Scale";
    static final String SHOW_TREE_NAME_LABEL = "Tree Name";
    static final String DISPLAY_SCALE_GRID_LABEL = "Scale Grid Lines";
    static final String DISPLAY_SCALE_GRID_TIP = "Draw faint reference lines at scale intervals across the tree (rings in the circular layout; phylograms only), so branch depths are easy to compare.";
    static final String GEOLOGIC_GRID_LABEL = "Time-Axis Grid Lines";
    static final String GEOLOGIC_GRID_TIP = "When a Time Axis is on, draw faint reference lines across the tree at its tick positions (the geologic band boundaries, or the calendar year ticks).";
    static final String GEOLOGIC_AGES_LABEL = "Geologic Boundary Ages";
    static final String GEOLOGIC_AGES_TIP = "When the Geologic time axis is on, label the coarser band's interval boundaries with their age (e.g. \"201.4 Ma\" at the base of the Jurassic).";
    static final String DISPLAY_SCALE_AXIS_LABEL = "Scale Axis";
    static final String DISPLAY_SCALE_AXIS_TIP = "Draw a labeled distance axis with tick marks (along the bottom, down the side when the root is at the top or bottom, and in the circular layout out from the root in the gap between the last tip and the first; phylograms only), so branch lengths can be read off directly.";
    static final String DISPLAY_HPD_BARS_LABEL = "Node Age Bars (HPD)";
    static final String DISPLAY_HPD_BARS_TIP = "On a dated (time-scaled) phylogram, draw a bar at each internal node spanning its age uncertainty (the node's phyloXML date min/max).";
    static final String DISPLAY_FOSSIL_RANGE_BARS_LABEL = "Fossil Range Bars (FAD/LAD)";
    static final String DISPLAY_FOSSIL_RANGE_BARS_TIP = "On a dated (time-scaled) phylogram, draw a stratigraphic-range bar at each fossil tip spanning its first-to-last appearance (the tip's phyloXML date min/max).";
    static final String DISPLAY_ZEBRA_STRIPES_LABEL = "Zebra Stripes";
    static final String DISPLAY_ZEBRA_STRIPES_TIP = "Shade every other tip row with a faint band, so a label is easy to track across a wide tree to its metadata columns.";
    static final String DISPLAY_BREAK_LONG_BRANCHES_LABEL = "Break Long Branches";
    static final String DISPLAY_BREAK_LONG_BRANCHES_TIP = "On a phylogram, draw an outlier-long branch (e.g. a distant outgroup) shortened with a break mark and give the rest of the tree the freed width. The true branch length is unchanged (still shown as its label).";
    static final String DISPLAY_INTERNAL_TAXONOMY_KEY_LABEL = "Internal Taxonomy Key";
    static final String DISPLAY_INTERNAL_TAXONOMY_KEY_TIP = "Show a draggable key of the distinct internal-node taxa (from inference / curation / clade annotation), grouped by rank with counts.";
    static final String DISPLAY_REVERSE_TIP_ORDER_LABEL = "Reverse Tip Order";
    static final String DISPLAY_REVERSE_TIP_ORDER_TIP = "Reverse the order of the tips (mirror the tree across the tip axis). In a root-top/bottom orientation the tips run sideways, so this flips them left-to-right. Rectangular layouts only.";
    static final String DISPLAY_TIP_LABELS_BELOW_COLUMNS_LABEL = "Tip Labels Below Columns";
    static final String DISPLAY_TIP_LABELS_BELOW_COLUMNS_TIP = "Clustergram layout: in a root-top/bottom orientation with metadata columns, draw the tip labels BELOW the columns (so the dendrogram sits directly on the tip-aligned grid) instead of between the tree and the columns.";
    static final String DISPLAY_LEGEND_COLUMN_LABEL = "Legend in Its Own Column";
    static final String DISPLAY_LEGEND_COLUMN_TIP = "Reserve a column at the right for the legend instead of letting it float over the tree -- its default corner, the top right, is where a root-left tree puts its top tips and its annotation-column headers. The window then shows what a rendered figure (and Save/Export as PDF) shows. Drag a legend anywhere and it gives the column back. Rectangular root-left only. No column where it would take more than 40% of the width or leave the tree no room: an export at a fixed size first draws the legend smaller (down to 6 pt) to keep it, and failing that puts the legends in a band across the bottom of the page, below the tree (drawn smaller too where the band would take more than a third of the page); otherwise a legend that fits in the empty strip above the tree goes there, a larger one stays at its corner.";
    static final String DISPLAY_BOLD_FOUND_LABELS_LABEL = "Bold Found Labels";
    static final String DISPLAY_BOLD_FOUND_LABELS_TIP = "Render the labels of found/selected nodes in bold, so search hits stand out. Works on screen and in exports.";
    static final String DISPLAY_DIM_NON_MATCHES_LABEL = "Dim Non-Matches";
    static final String DISPLAY_DIM_NON_MATCHES_TIP = "While a search or selection is active, fade non-matching labels toward the background so the hits stand out. Works on screen and in exports.";
    static final String CHECK_FOR_UPDATES_LABEL = "Check for Updates at Launch";
    static final String CHECK_FOR_UPDATES_TIP = "Off by default. When on, Archaeopteryx reads the public GitHub releases page of its own repository once, a moment after launch, and adds a quiet line to the Help menu if a newer version is out. Archaeopteryx has no server: nothing about you, your trees or your machine is sent anywhere, and any failure is silent.";
    static final String DISPLAY_PULSE_FOUND_NODES_LABEL = "Pulse Found Nodes";
    static final String DISPLAY_PULSE_FOUND_NODES_TIP = "Draw a gently pulsing halo around found/selected nodes to draw the eye (a static glow in exports; not in black-and-white; rectangular layouts only).";
    static final String NON_LINED_UP_CLADOGRAMS_LABEL = "Non-Lined Up Cladogram";
    static final String LABEL_DIRECTION_LABEL = "Radial Labels";
    static final String LABEL_DIRECTION_TIP = "To use radial node labels in radial and unrooted display types";
    static final String COLOR_LABELS_LABEL = "Colorize Labels Same as Parent Branch";
    static final String DISPLAY_NODE_BOXES_LABEL_EXT = "Shapes for External Nodes";
    static final String DISPLAY_NODE_BOXES_LABEL_INT = "Shapes for Internal Nodes";
    static final String DISPLAY_NODE_BOXES_LABEL_MARKED = "Shapes for Nodes with Visual Data";
    static final String INTERNAL_LABELS_ABOVE_BRANCH_LABEL = "Above Branch (Left of Node)";
    static final String INTERNAL_LABELS_RIGHT_OF_NODE_LABEL = "Right of Node";
    static final String INTERNAL_LABELS_ABOVE_BRANCH_TIP = "Place internal-node labels to the left of the node, right-aligned, on top of the branch";
    static final String INTERNAL_LABELS_RIGHT_OF_NODE_TIP = "Place internal-node labels to the right of the node (classic placement)";
    static final String SHOW_OVERVIEW_LABEL = "Overview";
    static final String NONUNIFORM_CLADOGRAMS_LABEL = "Lined Up Cladogram";
    static final String COLOR_LABELS_TIP = "To use parent branch colors for node labels as well, need to turn off taxonomy dependent colorization and turn on branch colorization for this to become apparent";
    static final String ABBREV_SN_LABEL = "Abbreviate Scientific Taxonomic Names";
    static final String ITALIC_SN_LABEL = "Italic Scientific Taxonomic Names";
    static final String ITALIC_SN_TIP = "To set scientific (Latin) taxonomic names in italics (e.g. Homo sapiens), per the publication convention; only the scientific-name part is italicized, not the code, common name or rank";
    static final String OUTLINE_FONTS_VECTOR_LABEL = "Outline Fonts (SVG/EPS export)";
    static final String OUTLINE_FONTS_VECTOR_TIP = "SVG/EPS export embeds no fonts; outlining renders text as vector shapes so viewers cannot substitute the figure font (recommended). Turn off to keep selectable/searchable text, at the risk of font substitution.";
    static final String TRANSPARENT_BG_LABEL = "Transparent Background (PNG)";
    static final String TRANSPARENT_BG_TIP = "Export PNG with a transparent (alpha) background instead of the solid figure background. Ignored for formats that cannot carry transparency (JPG, etc.).";
    static final String WHITE_BG_LABEL = "White Image Background";
    static final String WHITE_BG_TIP = "Export with the LIGHT theme -- white background and dark, legible labels -- regardless of the on-screen light/dark theme, so a figure is document-ready (no dark box, and not light-on-white). Applies to raster images (PNG/JPG/TIFF), 'Copy Image to Clipboard', and vector (SVG/EPS/PDF). Turn off to export exactly what is on screen (WYSIWYG). Transparent-PNG is unaffected.";
    static final String SHOW_CONF_STDDEV_LABEL = "Confidence Standard Deviations";
    static final String SHOW_MAD_CONF_LABEL    = "MAD Confidence Values (MAD/regular)";
    static final String USE_BRACKETS_FOR_CONF_IN_NH_LABEL = "Use Brackets for Confidence Values";
    // names the producers: it used to say "BEAST-style", and a TreeTime or Nextstrain user had no way to know it was theirs
    static final String PARSE_BRACKET_ANNOTATIONS_LABEL = "Read [&...] Annotations (BEAST, MrBayes, FigTree, TreeTime, Nextstrain)";
    static final String USE_INTERNAL_NAMES_FOR_CONF_IN_NH_LABEL = "Use Internal Node Names for Confidence Values";
    static final String TREE_PROPERTIES_LABEL = "Tree Properties…";
    static final String INFER_ANCESTOR_TAXONOMIES = "Infer Ancestor Taxonomies";
    static final String OBTAIN_SEQUENCE_AND_TAXONOMIC_INFORMATION = "Fetch Sequence & Taxonomic Data";
    JMenuBar _jmenubar;
    FoundSelectedCounter _found_selected_counter; // right-aligned menu-bar counter of highlighted (found+selected) nodes
    JMenu _file_jmenu;
    JMenu _tools_menu;
    JMenu _view_jmenu;
    JMenu _settings_jmenu;
    JMenu _help_jmenu;
    // Analysis menu
    JMenu _analysis_menu;
    JMenuItem _load_species_tree_item;
    JMenuItem _gsdi_item;
    JMenuItem _gsdir_item;
    JMenuItem _gsdir_taxonomy_item;
    JMenuItem _create_tanglegram_item;
    JMenuItem _lineage_inference;
    JMenuItem _check_internal_taxa;
    // file menu:
    JMenuItem _open_item;
    /** File -> Open Recent: rebuilt from the persisted history each time a file is opened. */
    JMenu     _open_recent_menu;
    JMenuItem _save_item;
    JMenuItem _save_all_item;
    JMenuItem _close_item;
    JMenuItem _exit_item;
    JMenuItem _new_item;
    JMenuItem _write_to_pdf_item;
    JMenuItem _write_to_jpg_item;
    JMenuItem _write_to_tif_item;
    JMenuItem _write_to_png_item;
    JMenuItem _copy_image_to_clipboard_item;
    JMenuItem _write_to_svg_item;
    JMenuItem _write_to_eps_item;
    JMenuItem _export_seqs_fasta_item;
    JMenuItem _export_node_data_item;
    JMenuItem _import_annotations_item;
    JMenuItem _error_log_item;
    JMenuItem _clear_overlays_jmi;
    /** Appears in the menu bar the first time something is logged, so a user knows there is something to send. */
    private JMenu _error_indicator_menu;
    /** The "something went wrong" marker: Okabe-Ito vermillion, the same one the duplication boxes use. A warning,
     *  not a fire alarm -- and colourblind-safe, which raw red is not. */
    private static final Color ERROR_MARKER_COLOR = new Color(0xD5, 0x5E, 0x00);
    /** Stand-in for the look-and-feel accent when it has none (FlatLaf always does). The one house accent, shared
     *  with the equalizer icon and the focus glow. */
    private static final Color ACCENT_FALLBACK = new Color(0x26, 0x75, 0xbf);

    /** For tests: the colour the "error logged" menu-bar marker is drawn in. */
    static Color errorMarkerColorForTest() {
        return ERROR_MARKER_COLOR;
    }
    JMenuItem _import_annotations_url_item;
    JMenuItem _load_alignment_item;
    JMenuItem _import_gtdb_item;
    JMenuItem _reimport_annotations_item;
    // tools menu:
    JMenuItem _midpoint_root_item;
    JMenuItem _mad_root_item;
    JMenuItem _best_clock_root_item;
    JMenuItem _color_rank_jmi;
    JMenuItem _node_style_selected_jmi;
    JMenuItem _clade_bands_jmi;
    JMenuItem _annotation_columns_jmi;
    JMenu _edit_jmenu;
    JMenuItem _undo_item;
    JMenuItem _redo_item;

    JMenuItem _obtain_seq_and_tax_information_jmi;
    JMenuItem _extract_label_data_jmi;
    JMenuItem _extract_dates_jmi;
    JMenuItem _remove_branch_color_item;
    JMenuItem _remove_visual_styles_item;
    JMenuItem _delete_selected_nodes_item;
    JMenuItem _delete_not_selected_nodes_item;
    // font size menu:
    // options menu:
    // _  screen and export
    JCheckBoxMenuItem _label_direction_cbmi;
    // _  screen display
    JRadioButtonMenuItem _non_lined_up_cladograms_rbmi;
    JRadioButtonMenuItem _ext_node_dependent_cladogram_rbmi;
    JCheckBoxMenuItem _show_scale_cbmi;                                                                                                                                                                                                      //TODO fix me
    JCheckBoxMenuItem _show_tree_name_cbmi;
    JCheckBoxMenuItem _show_scale_grid_cbmi;
    JCheckBoxMenuItem _show_scale_axis_cbmi;
    JCheckBoxMenuItem _show_hpd_bars_cbmi;
    JCheckBoxMenuItem _show_fossil_range_bars_cbmi;
    JCheckBoxMenuItem _show_zebra_stripes_cbmi;
    JCheckBoxMenuItem _break_long_branches_cbmi;
    JCheckBoxMenuItem _show_internal_taxonomy_key_cbmi;
    JCheckBoxMenuItem _tip_labels_below_columns_cbmi;
    JCheckBoxMenuItem _legend_column_cbmi;
    JCheckBoxMenuItem _reverse_tip_order_cbmi;
    JCheckBoxMenuItem _bold_found_labels_cbmi;
    JCheckBoxMenuItem _dim_non_matches_cbmi;
    JCheckBoxMenuItem _pulse_found_nodes_cbmi;
    JCheckBoxMenuItem _check_for_updates_cbmi;
    /** The Help menu's "Update available" line; null until a newer release is known (see showUpdateAvailable). */
    JMenuItem _update_available_item;
    JCheckBoxMenuItem _show_overview_cbmi;
    JCheckBoxMenuItem _abbreviate_scientific_names;
    JCheckBoxMenuItem _use_italic_scientific_names_cbmi;
    JCheckBoxMenuItem _outline_fonts_in_vector_export_cbmi;
    JCheckBoxMenuItem _transparent_export_background_cbmi;
    JCheckBoxMenuItem _graphics_export_white_background_cbmi;
    JCheckBoxMenuItem _color_labels_same_as_parent_branch;
    JCheckBoxMenuItem _show_default_node_shapes_internal_cbmi;
    JRadioButtonMenuItem _internal_labels_above_branch_rbmi;
    JRadioButtonMenuItem _internal_labels_right_of_node_rbmi;
    JCheckBoxMenuItem _show_default_node_shapes_external_cbmi;
    JCheckBoxMenuItem _show_default_node_shapes_for_marked_cbmi;
    JCheckBoxMenuItem _show_confidence_stddev_cbmi;
    JCheckBoxMenuItem _show_mad_confidence_cbmi;
    // _  export
    JCheckBoxMenuItem _graphics_export_visible_only_cbmi;
    JCheckBoxMenuItem _antialias_export_cbmi;
    JCheckBoxMenuItem _export_black_and_white_cbmi;
    // _  parsing
    JCheckBoxMenuItem _replace_underscores_cbmi;
    JCheckBoxMenuItem _allow_errors_in_distance_to_parent_cbmi;
    JCheckBoxMenuItem _use_brackets_for_conf_in_nh_export_cbmi;
    JCheckBoxMenuItem _use_internal_names_for_conf_in_nh_export_cbmi;
    JCheckBoxMenuItem _parse_beast_style_extended_nexus_tags_cbmi;
    // type menu:
    JMenu _type_menu;
    JCheckBoxMenuItem _rectangular_type_cbmi;
    JCheckBoxMenuItem _triangular_type_cbmi;
    JCheckBoxMenuItem _euro_type_cbmi;
    JCheckBoxMenuItem _rounded_type_cbmi;
    JCheckBoxMenuItem _unrooted_type_cbmi;
    JCheckBoxMenuItem _circular_type_cbmi;
    // view as text menu:
    JMenuItem _view_as_NH_item;
    JMenuItem _view_as_XML_item;
    JMenuItem _view_as_nexus_item;
    JMenuItem _tree_properties_item;
    JMenuItem _fit_to_window_item;
    JMenuItem _control_panel_item;
    JMenuItem _full_screen_item;
    private final FullScreen _full_screen = new FullScreen(this);
    JMenuItem _clustergram_item;
    /** View -> Order Matrix Columns: one radio item per mode, in menu order. */
    final java.util.EnumMap<MatrixColumnOrder.Mode, JRadioButtonMenuItem> _matrix_order_items =
            new java.util.EnumMap<MatrixColumnOrder.Mode, JRadioButtonMenuItem>(MatrixColumnOrder.Mode.class);
    JMenuItem _find_next_hit_item;
    JMenuItem _find_prev_hit_item;
    // help menu:
    JMenuItem _about_item;
    JMenuItem _keyboard_shortcuts_item;
    JMenuItem _cheat_sheet_item;
    JMenuItem _help_item;
    JMenuItem _website_item;
    JMenuItem _aptxjs_website_item;
    JMenuItem _references_item;

    //
    // Last-used file-dialog directory, kept separately per purpose (read / save / export) so each dialog reopens
    // where it was last left. Persisted across restarts by DirectoryPreferences; a purpose with no chosen (or a
    // no-longer-readable) directory falls back to the home/Desktop directory via getCurrentDir(...).
    final EnumMap<DirectoryPreferences.Category, File> _current_dirs = new EnumMap<>(DirectoryPreferences.Category.class);
    // A transient launch-time default (e.g. the working directory when opened from the command line with a tree):
    // it seeds where dialogs open before the user has chosen anything, but is NEVER persisted -- only directories
    // the user actually navigated to (stored in _current_dirs) are remembered across restarts.
    File _startup_dir;
    JFileChooser _writetopdf_filechooser;
    JFileChooser _save_filechooser;
    JFileChooser _writetographics_filechooser;
    // process menu:
    JMenu _process_menu;
    private EqualizerIcon _process_anim_icon;   // the gentle equalizer-bars activity indicator on the process menu
    private Timer         _process_anim_timer;
    private boolean _closed;
    private final List<Window> _viewer_windows = new ArrayList<>();
    /** Every viewer not yet disposed, standalone or nested in a host's window; weak, so a viewer a host drops
     *  without end() can still be collected. */
    private static final Set<MainFrame> LIVE_VIEWERS = Collections
            .synchronizedSet(Collections.newSetFromMap(new WeakHashMap<>()));
    MainPanel _mainpanel;
    Container _contentpane;
    /** The window a standalone viewer runs in, created by {@link MainFrameApplication}; null when another program
     *  hosts the viewer in a window of its own. */
    JFrame _window;
    /** True for a viewer from {@link MainFrameApplication#createEmbeddedInstance}: it leaves the look and feel alone
     *  and keeps no saved settings. */
    boolean _embedded;
    Configuration _configuration;
    Options _options;
    private Phylogeny _species_tree;
    /** The "no extra level" entry in the optional level-2 / level-3 rank choosers. */
    static final String CLADE_LEVEL_NONE = RankSourcePanel.NONE;
    /** The level-1 rank chooser's "turn it off" entry. Levels 2 and 3 have always had a "(none)", but level 1 did
     *  not, so once clades were annotated there was no way to remove them: {@link TreePanel#clearCladeBands()}
     *  existed with no caller outside the tests. Offered ONLY when there are bands to remove, so the entry never
     *  sits in the list as a no-op. Deliberately does not start with a bare rank word, so
     *  {@link AptxUtil#indexOfRank} cannot mistake it for one.
     *  <p>
     *  The wording is deliberately about DRAWING: it removes the boxes/bars/brackets, and does NOT undo the
     *  internal-node taxonomies that "Also write the clade taxa into the tree" may have written (those are tree
     *  data, with their own provenance sentence, and are undone with Undo). */
    static final String CLADE_LEVEL_CLEAR = "(none) — stop drawing the clade marks";
    // the rank last chosen in "Annotate Clades by Rank" / "Colorize Subtrees via Taxonomic Rank", pre-selected next
    // time (per session); null = first use
    private String _last_clade_rank;
    // the taxon source last chosen there (per session); null = first use -> TaxonSource.defaultFor
    private TaxonSource _last_taxon_source;
    final ProcessPool _process_pool;

    MainFrame() {
        LIVE_VIEWERS.add(this);
        _process_pool = ProcessPool.createInstance();
        _writetopdf_filechooser = new JFileChooser();
        _writetopdf_filechooser.setMultiSelectionEnabled(false);
        _writetopdf_filechooser.addChoosableFileFilter(pdffilter);
        _writetographics_filechooser = new JFileChooser();
        _writetographics_filechooser.setMultiSelectionEnabled(false);
        _writetographics_filechooser.addChoosableFileFilter(graphicsfilefilter);
        _save_filechooser = new JFileChooser();
        _save_filechooser.setMultiSelectionEnabled(false);
        _save_filechooser.setFileFilter(xmlfilter);
        _save_filechooser.addChoosableFileFilter(nhfilter);
        _save_filechooser.addChoosableFileFilter(nexusfilter);
        _save_filechooser.addChoosableFileFilter(_save_filechooser.getAcceptAllFileFilter());
        try {
            final String home_dir = System.getProperty("user.home");
            _save_filechooser.setCurrentDirectory(new File(home_dir));
            _writetopdf_filechooser.setCurrentDirectory(new File(home_dir));
            _writetographics_filechooser.setCurrentDirectory(new File(home_dir));
        } catch (final Exception e) {
            e.printStackTrace();
            // Do nothing. Not important.
        }
    }

    /**
     * Action performed.
     */
    @Override
    public void actionPerformed(final ActionEvent e) {
        final Object o = e.getSource();
        wholeTreeFor(o);

        if (o == _exit_item) {
            close();
        } else if (o == _gsdi_item) {
            if (isSubtreeDisplayed()) {
                return;
            }
            executeGSDI();
        } else if (o == _gsdir_item) {
            if (isSubtreeDisplayed()) {
                return;
            }
            executeGSDIR();
        } else if (o == _gsdir_taxonomy_item) {
            if (isSubtreeDisplayed()) {
                return;
            }
            executeGSDIRwithTaxonomySpeciesTree();
        } else if (o == _color_rank_jmi) {
            colorRank();
        } else if (o == _node_style_selected_jmi) {
            nodeStyleForSelectedNodes();
        } else if (o == _clade_bands_jmi) {
            labelCladesByRank();
        } else if (o == _annotation_columns_jmi) {
            chooseAnnotationFields();
        } else if (o == _undo_item) {
            undo();
        } else if (o == _redo_item) {
            redo();
        } else if (o == _remove_branch_color_item) {
            if (isSubtreeDisplayed()) {
                return;
            }
            removeBranchColors();
        } else if (o == _remove_visual_styles_item) {
            if (isSubtreeDisplayed()) {
                return;
            }
            removeVisualStyles();
        } else if (o == _midpoint_root_item) {
            if (isSubtreeDisplayed()) {
                return;
            }
            midpointRoot();
        } else if (o == _best_clock_root_item) {
            if (isSubtreeDisplayed()) {
                return;
            }
            bestClockRoot();
        } else if (o == _mad_root_item) {
            if (isSubtreeDisplayed()) {
                return;
            }
            madRoot();
        } else if (o == _delete_selected_nodes_item) {
            if (isSubtreeDisplayed()) {
                return;
            }
            deleteSelectedNodes(true);
        } else if (o == _delete_not_selected_nodes_item) {
            if (isSubtreeDisplayed()) {
                return;
            }
            deleteSelectedNodes(false);
        } else if (o == _tree_properties_item) {
            showTreeProperties();
        } else if (o == _view_as_NH_item) {
            viewAsText(TreeText.Format.NEWICK);
        } else if (o == _view_as_XML_item) {
            viewAsText(TreeText.Format.PHYLOXML);
        } else if (o == _view_as_nexus_item) {
            viewAsText(TreeText.Format.NEXUS);
        } else if (o == _fit_to_window_item) {
            showWhole();
        } else if (o == _control_panel_item) {
            getMainPanel().setControlPanelShown(!getMainPanel().isControlPanelShown());
        } else if (o == _full_screen_item) {
            fullScreen().toggle();
        } else if (o == _clustergram_item) {
            applyClustergramPreset();
        } else if (matrixOrderModeOf(o) != null) {
            setMatrixColumnOrderForCurrentTab(matrixOrderModeOf(o));
        } else if (o == _find_next_hit_item) {
            if (getCurrentTreePanel() != null) {
                getCurrentTreePanel().stepToFoundNode(1);
            }
        } else if (o == _find_prev_hit_item) {
            if (getCurrentTreePanel() != null) {
                getCurrentTreePanel().stepToFoundNode(-1);
            }
        } else if (o == _abbreviate_scientific_names) {
            updateOptions(getOptions());
        } else if (o == _use_italic_scientific_names_cbmi) {
            updateOptions(getOptions());
        } else if (o == _outline_fonts_in_vector_export_cbmi) {
            updateOptions(getOptions());
        } else if (o == _transparent_export_background_cbmi) {
            updateOptions(getOptions());
        } else if (o == _graphics_export_white_background_cbmi) {
            updateOptions(getOptions());
        } else if (o == _color_labels_same_as_parent_branch) {
            updateOptions(getOptions());
        } else if (o == _show_default_node_shapes_internal_cbmi) {
            updateOptions(getOptions());
        } else if (o == _internal_labels_above_branch_rbmi) {
            updateOptions(getOptions());
        } else if (o == _internal_labels_right_of_node_rbmi) {
            updateOptions(getOptions());
        } else if (o == _show_default_node_shapes_external_cbmi) {
            updateOptions(getOptions());
        } else if (o == _show_default_node_shapes_for_marked_cbmi) {
            updateOptions(getOptions());
        } else if (o == _non_lined_up_cladograms_rbmi) {
            updateOptions(getOptions());
            showWhole();
        } else if (o == _ext_node_dependent_cladogram_rbmi) {
            updateOptions(getOptions());
            showWhole();
        } else if (o == _parse_beast_style_extended_nexus_tags_cbmi) {
            updateOptions(getOptions());
        } else if (o == _show_scale_cbmi) {
            final List<TreePanel> whole = getMainPanel().treesSeenWhole();
            updateOptions(getOptions());
            scaleBarSwitched(whole);
        } else if (o == _show_tree_name_cbmi) {
            updateOptions(getOptions());
        } else if (o == _show_scale_grid_cbmi) {
            updateOptions(getOptions());
        } else if (o == _show_scale_axis_cbmi) {
            updateOptions(getOptions());
            // the scale axis reserves a tip-spread band (a side ruler in a vertical orientation, a bottom band in a
            // horizontal one); toggling it must re-fit so the reserve is applied/reclaimed and the axis clears the
            // tips -- but ONLY where the axis takes a band (a rectangular-family phylogram with a scale). A cladogram
            // and unrooted draw none, and circular draws its ruler in the seam, reserving nothing, so leave the view
            // (and any radial zoom) untouched there. showWhole re-fits to the viewport in BOTH orientations -- no preferred-size feedback,
            // so no depth-zoom drift (a plain fitWidth/fitHeight feeds the extent back and creeps the zoom by MOVE).
            final TreePanel tp = getCurrentTreePanel();
            if ((tp != null) && tp.scaleAxisAppliesToLayout()) {
                showWhole();
            }
        } else if (o == _show_hpd_bars_cbmi) {
            updateOptions(getOptions());
        } else if (o == _show_fossil_range_bars_cbmi) {
            updateOptions(getOptions());
        } else if (o == _show_zebra_stripes_cbmi) {
            updateOptions(getOptions());
        } else if (o == _break_long_branches_cbmi) {
            updateOptions(getOptions());
            // capping an outlier branch changes the depth scale / radial spread (the informative part reclaims the freed
            // width or disc), so re-fit whenever the toggle FLIPS -- ON to apply the capping, OFF to restore the uncapped
            // layout (the guard is option-INDEPENDENT: it asks whether this layout is one the feature affects, so OFF
            // re-fits too). Fires for a rectangular-family phylogram (unaligned "P" or aligned "A") AND for a radial
            // (circular / unrooted) phylogram -- the latter re-fits the radial zoom via showWhole -- but NOT for a
            // cladogram. showWhole re-fits to the viewport -> no preferred-size feedback / drift.
            final TreePanel tp = getCurrentTreePanel();
            if ((tp != null)
                    && (tp.breakLongBranchesRelevantToLayout() || tp.breakLongBranchesRelevantToRadialLayout())) {
                showWhole();
            }
        } else if (o == _show_internal_taxonomy_key_cbmi) {
            updateOptions(getOptions());
        } else if (o == _tip_labels_below_columns_cbmi) {
            updateOptions(getOptions());
        } else if (o == _legend_column_cbmi) {
            updateOptions(getOptions());
            // this one changes how much width the tree itself gets, so the layout has to be recomputed, not repainted
            showWhole();
        } else if (o == _reverse_tip_order_cbmi) {
            updateOptions(getOptions());
        } else if (o == _bold_found_labels_cbmi) {
            updateOptions(getOptions());
            remeasureLabelReservations();
        } else if (o == _dim_non_matches_cbmi) {
            updateOptions(getOptions());
        } else if (o == _pulse_found_nodes_cbmi) {
            updateOptions(getOptions());
        } else if (o == _check_for_updates_cbmi) {
            updateOptions(getOptions());
        } else if (o == _update_available_item) {
            openReleasesPage();
        } else if (o == _show_confidence_stddev_cbmi) {
            updateOptions(getOptions());
        } else if (o == _show_mad_confidence_cbmi) {
            updateOptions(getOptions());
        } else if (o == _use_brackets_for_conf_in_nh_export_cbmi) {
            if (_use_brackets_for_conf_in_nh_export_cbmi.isSelected()) {
                _use_internal_names_for_conf_in_nh_export_cbmi.setSelected(false);
            }
            updateOptions(getOptions());
        } else if (o == _use_internal_names_for_conf_in_nh_export_cbmi) {
            if (_use_internal_names_for_conf_in_nh_export_cbmi.isSelected()) {
                _use_brackets_for_conf_in_nh_export_cbmi.setSelected(false);
            }
            updateOptions(getOptions());
        } else if (o == _label_direction_cbmi) {
            updateOptions(getOptions());
        } else if (o == _show_overview_cbmi) {
            updateOptions(getOptions());
            if (getCurrentTreePanel() != null) {
                getCurrentTreePanel().updateOvSizes();
            }
        } else if ((o == _rectangular_type_cbmi) || (o == _triangular_type_cbmi)
                || (o == _euro_type_cbmi) || (o == _rounded_type_cbmi)
                || (o == _unrooted_type_cbmi) || (o == _circular_type_cbmi)) {
            typeChanged(o);
        } else if (o == _about_item) {
            about();
        } else if (o == _keyboard_shortcuts_item) {
            KeyboardShortcuts.show(this);
        } else if (o == _cheat_sheet_item) {
            ControlPanelCheatSheet.show(this);
        } else if (o == _references_item) {
            showReferences();
        } else if (o == _help_item) {
            try {
                AptxUtil.openWebsite(AptxConstants.APTX_DOC_SITE);
            } catch (final IOException e1) {
                ForesterUtil.printErrorMessage(AptxConstants.PRG_NAME, e1.toString());
            }
        } else if (o == _website_item) {
            try {
                AptxUtil.openWebsite(AptxConstants.APTX_WEB_SITE);
            } catch (final IOException e1) {
                ForesterUtil.printErrorMessage(AptxConstants.PRG_NAME, e1.toString());
            }
        } else if (o == _aptxjs_website_item) {
            try {
                AptxUtil.openWebsite(AptxConstants.APTX_JS_WEB_SITE);
            } catch (final IOException e1) {
                ForesterUtil.printErrorMessage(AptxConstants.PRG_NAME, e1.toString());
            }
        } else if (o == _write_to_pdf_item) {
            final File curr_dir = writeToPdf(_mainpanel.getCurrentPhylogeny(),
                    getMainPanel(),
                    _writetopdf_filechooser,
                    getCurrentDir(DirectoryPreferences.Category.EXPORT),
                    getContentPane(),
                    this);
            if (curr_dir != null) {
                setCurrentDir(DirectoryPreferences.Category.EXPORT, curr_dir);
            }
        } else if (o == _save_all_item) {
            writeAllToFile();
        } else if (o == _write_to_jpg_item) {
            final File new_dir = writeToGraphicsFile(_mainpanel.getCurrentPhylogeny(),
                    GraphicsExportType.JPG,
                    _mainpanel,
                    _writetographics_filechooser,
                    this,
                    getContentPane(),
                    getCurrentDir(DirectoryPreferences.Category.EXPORT));
            if (new_dir != null) {
                setCurrentDir(DirectoryPreferences.Category.EXPORT, new_dir);
            }
        } else if (o == _write_to_tif_item) {
            final File new_dir = writeToGraphicsFile(_mainpanel.getCurrentPhylogeny(),
                    GraphicsExportType.TIFF,
                    _mainpanel,
                    _writetographics_filechooser,
                    this,
                    getContentPane(),
                    getCurrentDir(DirectoryPreferences.Category.EXPORT));
            if (new_dir != null) {
                setCurrentDir(DirectoryPreferences.Category.EXPORT, new_dir);
            }
        } else if (o == _write_to_png_item) {
            final File new_dir = writeToGraphicsFile(_mainpanel.getCurrentPhylogeny(),
                    GraphicsExportType.PNG,
                    _mainpanel,
                    _writetographics_filechooser,
                    this,
                    getContentPane(),
                    getCurrentDir(DirectoryPreferences.Category.EXPORT));
            if (new_dir != null) {
                setCurrentDir(DirectoryPreferences.Category.EXPORT, new_dir);
            }
        } else if (o == _copy_image_to_clipboard_item) {
            copyImageToClipboard();
        } else if (o == _write_to_svg_item) {
            final File new_dir = writeToGraphicsFile(_mainpanel.getCurrentPhylogeny(),
                    GraphicsExportType.SVG,
                    _mainpanel,
                    _writetographics_filechooser,
                    this,
                    getContentPane(),
                    getCurrentDir(DirectoryPreferences.Category.EXPORT));
            if (new_dir != null) {
                setCurrentDir(DirectoryPreferences.Category.EXPORT, new_dir);
            }
        } else if (o == _write_to_eps_item) {
            final File new_dir = writeToGraphicsFile(_mainpanel.getCurrentPhylogeny(),
                    GraphicsExportType.EPS,
                    _mainpanel,
                    _writetographics_filechooser,
                    this,
                    getContentPane(),
                    getCurrentDir(DirectoryPreferences.Category.EXPORT));
            if (new_dir != null) {
                setCurrentDir(DirectoryPreferences.Category.EXPORT, new_dir);
            }
        } else if (o == _export_seqs_fasta_item) {
            exportSequencesAsFasta();
        } else if (o == _export_node_data_item) {
            exportNodeDataAsTsv();
        } else if (o == _import_annotations_item) {
            importAnnotations();
        } else if (o == _load_alignment_item) {
            loadAlignmentFasta();
        } else if (o == _import_gtdb_item) {
            importGtdbTaxonomy();
        } else if (o == _import_annotations_url_item) {
            importAnnotationsFromUrl();
        } else if (o == _reimport_annotations_item) {
            reimportAnnotations();
        }  else if (o == _save_item) {
            final File new_dir = writeToFile(_mainpanel.getCurrentPhylogeny(),
                    getMainPanel(),
                    _save_filechooser,
                    getCurrentDir(DirectoryPreferences.Category.SAVE),
                    getContentPane(),
                    this);
            if (new_dir != null) {
                setCurrentDir(DirectoryPreferences.Category.SAVE, new_dir);
            }
        } else if (o == _graphics_export_visible_only_cbmi) {
            updateOptions(getOptions());
        } else if (o == _antialias_export_cbmi) {
            updateOptions(getOptions());
        } else if (o == _export_black_and_white_cbmi) {
            updateOptions(getOptions());
        } else if (o == _check_internal_taxa) {
            if (isSubtreeDisplayed()) {
                JOptionPane.showMessageDialog(this, "Subtree is shown.", "Cannot check internal taxa",
                        JOptionPane.ERROR_MESSAGE);
                return;
            }
            checkInternalTaxa();
        } else if (o == _lineage_inference) {
            if (isSubtreeDisplayed()) {
                JOptionPane.showMessageDialog(this,
                        "Subtree is shown.",
                        "Cannot infer ancestral taxonomies",
                        JOptionPane.ERROR_MESSAGE);
                return;
            }
            executeLineageInference();
        }
        _contentpane.repaint();
    }

    public Configuration getConfiguration() {
        return _configuration;
    }

    /**
     * This method returns the current external node data which
     * has been selected by the user by clicking the "Return ..."
     * menu item. This method is expected to be called from Javascript or
     * something like it.
     *
     * @return current external node data as String
     */

    public MainPanel getMainPanel() {
        return _mainpanel;
    }

    public Options getOptions() {
        return _options;
    }

    public ProcessPool getProcessPool() {
        return _process_pool;
    }

    public void showWhole() {
        _mainpanel.getControlPanel().showWhole();
    }

    /** The viewer's menu bar: a standalone viewer installs it in its own window, a host program in the host's. */
    public JMenuBar getJMenuBar() {
        return _jmenubar;
    }

    /**
     * Tears this viewer down at once, without asking: unsaved edits are discarded, so a host that wants a
     * confirmation asks before calling this. Disposes the viewer's own window, if it has one, and every non-modal
     * window it opened; work that completes afterwards changes nothing. A modal dialog that a host's window owns
     * stays open until the user dismisses it.
     */
    public void dispose() {
        _closed = true;
        LIVE_VIEWERS.remove(this);
        stopProcessAnimation();
        fullScreen().dispose();
        for (final Window window : new ArrayList<>(_viewer_windows)) {
            window.dispose();
        }
        _mainpanel.terminate();
        _contentpane.removeAll();
        setVisible(false);
        if (_window != null) {
            _window.dispose();
        }
    }

    Container getContentPane() {
        return this;
    }

    public void updateProcessMenu() {
        // In general Swing is not thread safe.
        // See "Swing's Threading Policy".
        SwingUtilities.invokeLater(this::doUpdateProcessMenu);
    }

    /** Opens the tree-font chooser owned by, and centred on, {@code owner}: the window it is asked from (the Settings
     *  dialog), so it stays above that window. A Frame or a Dialog, as JDialog requires of an owner. */
    void chooseFont(final Window owner) {
        final FontChooser fc = new FontChooser(owner);
        fc.setFont(getMainPanel().getTreeFontSet().getBaseFont()); // the user size, not the transient auto-shrunk one
        fc.showDialog(owner, "Select the Base Font");
        getMainPanel().getTreeFontSet().setBaseFont(fc.getFont());
        getControlPanel().displayedPhylogenyMightHaveChanged(true);
        if (getMainPanel().getCurrentTreePanel() != null) {
            getMainPanel().getCurrentTreePanel().resetPreferredSize();
            getMainPanel().getCurrentTreePanel().updateOvSizes();
        }

        repaint();
    }

    /**
     * Applies a few figure-display preferences programmatically to the currently displayed tree. The MSA
     * compactor opens a tree window from another package and wants a compact font and a visible scale bar for
     * the compacted-alignment tree; it can no longer push these through {@link Configuration} (which no longer
     * seeds {@link Options}), so it calls this right after {@link Archaeopteryx#createApplication}.
     *
     * @param base_font_family the tree font family, or {@code null} to leave the current font unchanged
     * @param base_font_size   the tree font size in points; ignored when {@code <= 0}
     * @param show_scale       whether to show the scale bar
     */
    public void applyTreeDisplayPreferences(final String base_font_family, final int base_font_size,
                                            final boolean show_scale) {
        final List<TreePanel> whole = getMainPanel().treesSeenWhole();
        getOptions().setShowScale(show_scale);
        if (_show_scale_cbmi != null) {
            _show_scale_cbmi.setSelected(show_scale); // or the next menu action takes the bar away again
        }
        if ((base_font_family != null) && (base_font_size > 0)) {
            final Font base_font = new Font(base_font_family, Font.PLAIN, base_font_size);
            getOptions().setBaseFont(base_font);
            getMainPanel().getTreeFontSet().setBaseFont(base_font);
        }
        // re-derive the label-width-driven layout at the new font (mirrors chooseFont)
        getControlPanel().displayedPhylogenyMightHaveChanged(true);
        final TreePanel tp = getMainPanel().getCurrentTreePanel();
        if (tp != null) {
            tp.resetPreferredSize();
            tp.updateOvSizes();
        }
        scaleBarSwitched(whole); // the bar's band under a root-left tree
        repaint();
    }

    /**
     * The scale bar was switched on or off, for every tab of the window. Under a root-left tree the bar has a band
     * of its own below the last row: a tree that was seen whole ({@code whole}, taken BEFORE the switch) is fitted
     * to the window again, one in a tab behind when that is next selected; a zoomed one keeps its zoom and its
     * place, only its scroll extent follows.
     */
    private void scaleBarSwitched(final List<TreePanel> whole) {
        final List<TreePanel> fit = new ArrayList<>();
        for (final TreePanel tp : getMainPanel().getTreePanels()) {
            if ((tp == null) || !tp.scaleBarTakesBand()) {
                continue;
            }
            if (whole.contains(tp)) {
                fit.add(tp);
            } else {
                tp.resetPreferredSize();
                tp.revalidate();
                tp.repaint();
            }
        }
        getMainPanel().fitTrees(fit);
    }

    private void deleteSelectedNodes(final boolean delete) {
        final String function = delete ? "Delete" : "Retain";
        final Phylogeny phy = getMainPanel().getCurrentPhylogeny();
        final int ext = (phy == null) ? 0 : phy.getNumberOfExternalNodes();
        // the external tips the user has selected (search a/b + manual clicks; branch-click a clade to select its
        // tips) -- shared with the export/protect scope so all three treat a selection identically (no internal
        // expansion). selectedExternalTips tolerates a null phy / empty selection, returning no tips.
        final TreePanel tp = getCurrentTreePanel();
        final List<PhylogenyNode> nodes = (tp == null) ? new ArrayList<>()
                : NodeDataExporter.selectedExternalTips(phy, tp.getFoundNodesAsListOfPhylogenyNodes());
        switch (AptxUtil.nodePruningOutcome(ext, nodes.size(), delete)) {
            case NO_TREE:
                JOptionPane.showMessageDialog(this,
                        "Load a tree with at least two external nodes before using \"" + function
                                + " Selected Nodes\".",
                        "Cannot " + function.toLowerCase() + " nodes",
                        JOptionPane.ERROR_MESSAGE);
                return;
            case NO_SELECTION:
                JOptionPane.showMessageDialog(this,
                        "Select one or more external nodes first — shift-click them in the tree, or use the \"Search\" "
                                + "field to find and highlight them — then choose \"" + function
                                + " Selected Nodes\" again.",
                        "No external nodes selected to " + function.toLowerCase(),
                        JOptionPane.ERROR_MESSAGE);
                return;
            case WOULD_REMOVE_ALL:
                JOptionPane.showMessageDialog(this,
                        "That would remove every external node, leaving an empty tree.",
                        "Cannot " + function.toLowerCase() + " all nodes",
                        JOptionPane.ERROR_MESSAGE);
                return;
            default:
                break;
        }
        final int todo = nodes.size();
        final int res = delete ? (ext - todo) : todo;
        final int result = JOptionPane.showConfirmDialog(null, function + " " + todo
                + " external node(s), from a total of " + ext + " external nodes," + "\nresulting in tree with " + res
                + " nodes?", function + " external nodes", JOptionPane.OK_CANCEL_OPTION);
        if (result == JOptionPane.OK_OPTION) {
            getCurrentTreePanel().pushUndoCheckpoint(delete ? "Delete Nodes" : "Retain Nodes");
            if (!delete) {
                final List<PhylogenyNode> to_delete = new ArrayList<>();
                for (final PhylogenyNodeIterator it = phy.iteratorExternalForward(); it.hasNext(); ) {
                    final PhylogenyNode n = it.next();
                    if (!nodes.contains(n)) {
                        to_delete.add(n);
                    }
                }
                for (final PhylogenyNode n : to_delete) {
                    getCurrentTreePanel().deleteFromShownTree(n, false);
                }
            } else {
                for (final PhylogenyNode n : nodes) {
                    getCurrentTreePanel().deleteFromShownTree(n, false);
                }
            }
            resetSearch();
            // pruning changes the tree's STRUCTURE, so every derived model has to be recomputed -- including the
            // ones holding node references (the clade bands). One call, so this cannot drift again.
            getCurrentTreePanel().afterTreeStructureChanged();
            getCurrentTreePanel().setEdited(true);
            repaint();
        }
    }

    private void doUpdateProcessMenu() {
        if (_closed) {
            return;
        }
        if (_process_pool.size() > 0) {
            if (_process_menu == null) {
                _process_menu = createMenu("", getConfiguration());
                _process_anim_icon = new EqualizerIcon(16, 12, 4);
                _process_menu.setIcon(_process_anim_icon);
            }
            // a running task is "in progress", not an error -> use the FlatLaf theme accent, not red
            final Color accent = UIManager.getColor("Component.accentColor");
            _process_menu.setForeground(accent != null ? accent : ACCENT_FALLBACK);
            _process_menu.removeAll();
            final String text = "processes running: " + _process_pool.size();
            _process_menu.setText(text);
            _jmenubar.add(_process_menu);
            for (int i = 0; i < _process_pool.size(); ++i) {
                final ProcessRunning p = _process_pool.getProcessByIndex(i);
                final boolean cancellable = (p.getProcess() != null) && !p.getProcess().isCancelled();
                final JMenuItem item = customizeJMenuItem(new JMenuItem(
                        p.getName() + " [" + p.getStart() + "]" + (cancellable ? "  — click to cancel" : "")));
                if (cancellable) {
                    item.addActionListener(e -> p.getProcess().requestCancel());
                }
                _process_menu.add(item);
            }
            startProcessAnimation();
        } else {
            stopProcessAnimation();
            if (_process_menu != null) {
                _process_menu.removeAll();
                _jmenubar.remove(_process_menu);
            }
        }
        _jmenubar.validate();
        _jmenubar.repaint();
        repaint();
    }

    /** Runs the gentle equalizer-bars animation on the process menu (~6 fps: advance the phase + repaint). */
    private void startProcessAnimation() {
        if (_process_anim_timer == null) {
            _process_anim_timer = new Timer(160, e -> {
                if (_process_anim_icon != null) {
                    _process_anim_icon.advance();
                    if (_process_menu != null) {
                        _process_menu.repaint();
                    }
                }
            });
        }
        if (!_process_anim_timer.isRunning()) {
            _process_anim_timer.start();
        }
    }

    private void stopProcessAnimation() {
        if ((_process_anim_timer != null) && _process_anim_timer.isRunning()) {
            _process_anim_timer.stop();
        }
    }

    boolean isProcessAnimationRunningForTest() {
        return (_process_anim_timer != null) && _process_anim_timer.isRunning();
    }

    /** True once {@link #dispose()} has torn this viewer down. */
    public boolean isClosed() {
        return _closed;
    }

    /** Records a window this viewer opened, so that dispose() closes it while a host program runs on; once the
     *  viewer is closed, disposes the window instead and returns false. */
    boolean addViewerWindow(final Window window) {
        if (_closed) {
            window.dispose();
            return false;
        }
        _viewer_windows.add(window);
        window.addWindowListener(new java.awt.event.WindowAdapter() {

            @Override
            public void windowClosed(final java.awt.event.WindowEvent e) {
                _viewer_windows.remove(window);
            }
        });
        return true;
    }

    void showViewerWindow(final Window window) {
        if (addViewerWindow(window)) {
            window.setVisible(true);
        }
    }

    private void removeBranchColors() {
        if (getMainPanel().getCurrentPhylogeny() != null) {
            getMainPanel().getCurrentTreePanel().pushUndoCheckpoint("Delete Branch Colors");
            AptxUtil.removeBranchColors(getMainPanel().getCurrentPhylogeny());
            if (getMainPanel().getCurrentTreePanel() != null) {
                getMainPanel().getCurrentTreePanel().clearRankLegend(); // the rank legend no longer reflects the tree
            }
        }
    }

    private void removeVisualStyles() {
        if (getMainPanel().getCurrentPhylogeny() != null) {
            getMainPanel().getCurrentTreePanel().pushUndoCheckpoint("Delete Visual Styles");
            AptxUtil.removeVisualStyles(getMainPanel().getCurrentPhylogeny());
        }
    }

    private void writeAllToFile() {
        if ((getMainPanel().getTabbedPane() == null) || (getMainPanel().getTabbedPane().getTabCount() < 1)) {
            return;
        }
        final File my_dir = getCurrentDir(DirectoryPreferences.Category.SAVE);
        if (my_dir != null) {
            _save_filechooser.setCurrentDirectory(my_dir);
        }
        _save_filechooser.setSelectedFile(new File(""));
        final int result = _save_filechooser.showSaveDialog(_contentpane);
        final File file = _save_filechooser.getSelectedFile();
        setCurrentDir(DirectoryPreferences.Category.SAVE, _save_filechooser.getCurrentDirectory());
        if ((file != null) && (result == JFileChooser.APPROVE_OPTION)) {
            if (file.exists()) {
                final int i = JOptionPane.showConfirmDialog(this,
                        file + " already exists. Overwrite?",
                        "Warning",
                        JOptionPane.OK_CANCEL_OPTION,
                        JOptionPane.WARNING_MESSAGE);
                if (i != JOptionPane.OK_OPTION) {
                    return;
                } else {
                    try {
                        file.delete();
                    } catch (final Exception e) {
                        JOptionPane.showMessageDialog(this,
                                "Failed to delete: " + file,
                                "Error",
                                JOptionPane.WARNING_MESSAGE);
                    }
                }
            }
            final int count = getMainPanel().getTabbedPane().getTabCount();
            final List<Phylogeny> trees = new ArrayList<>();
            for (int i = 0; i < count; ++i) {
                getMainPanel().getTreePanels().get(i).workOnWholeTree(); // the file holds every tip of every tab
                final Phylogeny phy = getMainPanel().getPhylogeny(i);
                if (ForesterUtil.isEmpty(phy.getName())
                        && !ForesterUtil.isEmpty(getMainPanel().getTabbedPane().getTitleAt(i))) {
                    phy.setName(getMainPanel().getTabbedPane().getTitleAt(i));
                }
                trees.add(phy);
                getMainPanel().getTreePanels().get(i).syncTimeAxisConfigToTree(); // embed each tab's Time-Axis config
                getMainPanel().getTreePanels().get(i).syncFigureToTree(); // ...and each tab's own figure
                getMainPanel().getTreePanels().get(i).setEdited(false);
            }
            final PhylogenyWriter writer = new PhylogenyWriter();
            try {
                writer.toPhyloXML(file, trees, 0, ForesterUtil.LINE_SEPARATOR);
            } catch (final IOException e) {
                JOptionPane.showMessageDialog(this,
                        "Failed to write to: " + file,
                        "Error",
                        JOptionPane.WARNING_MESSAGE);
            }
        }
    }

    void activateSaveAllIfNeeded() {
        final boolean multiple_trees = (getMainPanel().getTabbedPane() != null)
                && (getMainPanel().getTabbedPane().getTabCount() > 1);
        _save_all_item.setEnabled(multiple_trees);
        // a tanglegram compares two trees, so the item is only enabled once at least two are loaded
        if (_create_tanglegram_item != null) {
            _create_tanglegram_item.setEnabled(multiple_trees);
        }
    }

    /**
     * Opens the error log in whatever the desktop uses for a text file, falling back to showing the path when
     * there is no desktop integration -- a user who cannot open it can still find it.
     */
    void showErrorLog() {
        // the installed log knows the path it captured at install time; recomputing it from the system property
        // would point somewhere else if that property has changed since
        final java.nio.file.Path f = (ErrorLog.instance() != null) ? ErrorLog.instance().getFile()
                : ErrorLog.defaultFile();
        if (!java.nio.file.Files.exists(f)) {
            JOptionPane.showMessageDialog(this,
                    "No errors have been logged.\n\nIf something does go wrong, Archaeopteryx writes it to:\n" + f,
                    "Error Log", JOptionPane.INFORMATION_MESSAGE);
            return;
        }
        if (ErrorLog.instance() != null) {
            ErrorLog.instance().flushRepeats(); // write the pending "repeated N times" tail before it is read
        }
        try {
            if (java.awt.Desktop.isDesktopSupported()
                    && java.awt.Desktop.getDesktop().isSupported(java.awt.Desktop.Action.OPEN)) {
                java.awt.Desktop.getDesktop().open(f.toFile());
                return;
            }
        }
        catch (final Exception ignored) {
            // fall through to just telling the user where it is
        }
        JOptionPane.showMessageDialog(this, "The error log is at:\n" + f, "Error Log",
                                      JOptionPane.INFORMATION_MESSAGE);
    }

    /**
     * Re-measures the tip-label width reservation on EVERY open tab.
     * <p>
     * That reservation is where the alignment track, the annotation columns and the clade bands start, and it is
     * computed once per layout -- not per search. "Bold Found Labels" draws a hit in a WIDER font, so switching it
     * on has to re-measure or the next search's bold label is drawn on top of the alignment. It is a GLOBAL option
     * while the reservation is per tab, and a tab switch does not re-measure, so every tab has to be done now
     * rather than only the one in front.
     */
    private void remeasureLabelReservations() {
        if ((getMainPanel() == null) || (getMainPanel().getTreePanels() == null)) {
            return;
        }
        for (final TreePanel tp : getMainPanel().getTreePanels()) {
            if ((tp != null) && (tp.getPhylogeny() != null) && !tp.getPhylogeny().isEmpty()) {
                tp.calculateLongestExtNodeInfo();
                tp.resetPreferredSize(); // the tracks moved: the scrollable extent has to follow them
            }
        }
        if (getMainPanel().getCurrentTreePanel() != null) {
            getMainPanel().adjustJScrollPane();
            getMainPanel().getCurrentTreePanel().repaint();
        }
    }

    /**
     * Switches off every overlay on the current tree in one action -- the inverse of a saved figure, and the answer
     * to "once the clade bands are there they are hard to remove". Only the overlays: the layout and which labels
     * are drawn are left alone, because clearing overlays should not also re-orient the tree or strip its labels.
     */
    void clearAllOverlays() {
        final TreePanel tp = (_mainpanel == null) ? null : _mainpanel.getCurrentTreePanel();
        if (tp == null) {
            return;
        }
        FigureSpec.overlaysOff().applyTo(tp);
        if (getControlPanel() != null) {
            // the dropdowns must follow, or one would keep naming a property nothing draws any more -- and
            // re-picking that same entry fires no change event, so the user could not get it back
            getControlPanel().setColorByPropertySelectionToNone();
            getControlPanel().setSizeByPropertySelectionToNone();
            getControlPanel().setAncestralPieSelectionToNone();
            getControlPanel().fitWidth(); // the columns/bars gave back their reserved width
        }
        tp.repaint();
        repaint();
    }

    /**
     * Puts a quiet marker in the menu bar the first time an error is logged. Deliberately NOT a dialog: the failure
     * that motivated this recurred on every repaint, so a dialog per error would have made the app unusable.
     */
    /**
     * Raises the marker if anything has already been logged. Called at the end of frame construction, because the
     * log is installed BEFORE any frame exists: an error during start-up fires the one-shot callback while there is
     * no frame (or no menu bar) to put a marker on, and without this that error would never be surfaced at all.
     */
    void showErrorIndicatorIfAnyLogged() {
        if ((ErrorLog.instance() != null) && ErrorLog.instance().hasErrors()) {
            showErrorIndicator();
        }
    }

    /** Raises the marker on every open frame. This is the callback {@link ErrorLog} runs on the first error --
     *  a named method rather than a lambda at the call site, so the same code is what gets tested. */
    /** For the error log's out-of-memory entry: what every open tab holds -- its tree, its undo history and the
     *  paint's four occupancy grids -- one line per tab, so the entry names the holder and not just whoever
     *  allocated last. Reads sizes only; safe from the handler's thread. */
    static String describeHeapForLog() {
        final StringBuilder sb = new StringBuilder();
        for (final MainFrame mf : LIVE_VIEWERS.toArray(new MainFrame[0])) {
            if (mf.getMainPanel() == null) {
                continue;
            }
            for (final TreePanel tp : mf.getMainPanel().getTreePanels()) {
                sb.append((sb.length() == 0) ? "" : "\n").append(tp.memoryFootprint());
            }
        }
        return sb.toString();
    }

    static void showErrorIndicatorOnAllFrames() {
        javax.swing.SwingUtilities.invokeLater(() -> {
            for (final MainFrame mf : LIVE_VIEWERS.toArray(new MainFrame[0])) {
                mf.showErrorIndicator();
            }
        });
    }

    void showErrorIndicator() {
        if ((_jmenubar == null) || (_error_indicator_menu != null)) {
            return;
        }
        _error_indicator_menu = createMenu("⚠ error logged", getConfiguration());
        _error_indicator_menu.setToolTipText("Something went wrong and was written to the error log.");
        _error_indicator_menu.setForeground(ERROR_MARKER_COLOR);
        final JMenuItem open = customizeJMenuItem(new JMenuItem("Show Error Log"));
        open.addActionListener(e -> showErrorLog());
        _error_indicator_menu.add(open);
        final JMenuItem dismiss = customizeJMenuItem(new JMenuItem("Dismiss"));
        dismiss.addActionListener(e -> {
            _jmenubar.remove(_error_indicator_menu);
            _error_indicator_menu = null; // else the guard above would keep the marker away for the whole session
            _jmenubar.revalidate();
            _jmenubar.repaint();
        });
        _error_indicator_menu.add(dismiss);
        _jmenubar.add(_error_indicator_menu);
        _jmenubar.revalidate();
        _jmenubar.repaint();
    }

    /**
     * The text of the Help menu's update line. Deliberately SHORT: the line is inserted into the Help menu long
     * after the menu was built, and the old label ("Update available: Archaeopteryx x.y.z", in bold) was half as
     * wide again as the whole rest of the menu -- so it forced the popup wider than everything around it, which is
     * where the reported clipping came from. Keeping it narrower than the menu's own items means nothing has to
     * re-measure and nothing can be cut off. ("Archaeopteryx" is redundant inside Archaeopteryx's Help menu
     * anyway.) Pure.
     */
    static String updateAvailableLabel(final String version) {
        return "New version available: " + version;
    }

    /**
     * A newer official release exists: put a line at the top of the Help menu that says so and opens the releases
     * page. Called on the EDT by {@link UpdateCheck}; idempotent (a repeat just refreshes the text).
     */
    void showUpdateAvailable(final String version) {
        if ((_help_jmenu == null) || (version == null)) {
            return;
        }
        if (_update_available_item == null) {
            // A quiet line, in the menu's OWN font and colour: the user asked to be told, not to be nagged.
            // customizeJMenuItem is what sets that font -- an item added without it falls back to a larger
            // FlatLaf default (the same trap as the Collapse-Branches submenu), which is both loud and wide.
            _update_available_item = customizeJMenuItem(new JMenuItem());
            _update_available_item.setToolTipText("Opens the public releases page in your browser.");
            _help_jmenu.insert(_update_available_item, 0);
            _help_jmenu.insertSeparator(1);
        }
        _update_available_item.setText(updateAvailableLabel(version));
    }

    /** Starts the silent launch-time update check, if the setting allows it (see {@link UpdateCheck}). */
    void startUpdateCheckIfEnabled() {
        if ((getOptions() != null) && getOptions().isCheckForUpdatesAtLaunch()) {
            UpdateCheck.startAtLaunch(AptxConstants.VERSION, this::showUpdateAvailable);
        }
    }

    private void openReleasesPage() {
        try {
            AptxUtil.launchWebBrowser(new URI(UpdateCheck.RELEASES_PAGE), AptxConstants.PRG_NAME);
        } catch (final Exception e) {
            JOptionPane.showMessageDialog(this, "Could not open " + UpdateCheck.RELEASES_PAGE + ":\n" + e.getMessage(),
                    "Error", JOptionPane.ERROR_MESSAGE);
        }
    }

    void buildHelpMenu() {
        _help_jmenu = createMenu("Help", getConfiguration());
        _help_jmenu.setToolTipText("Documentation, web links, and program information");
        _help_jmenu.add(_help_item = new JMenuItem("Documentation"));
        _help_jmenu.addSeparator();
        _help_jmenu.add(_website_item = new JMenuItem("Archaeopteryx Home"));
        _help_jmenu.add(_aptxjs_website_item = new JMenuItem("Archaeopteryx.js (online version)"));
        _help_jmenu.add(_references_item = new JMenuItem("References"));
        _help_jmenu.addSeparator();
        _help_jmenu.add(_keyboard_shortcuts_item = new JMenuItem("Keyboard Shortcuts"));
        _help_jmenu.add(_cheat_sheet_item = new JMenuItem("Control Panel Cheat Sheet"));
        _help_jmenu.addSeparator();
        _help_jmenu.add(_error_log_item = new JMenuItem("Show Error Log"));
        customizeJMenuItem(_error_log_item);
        _error_log_item.setToolTipText("Open the file Archaeopteryx writes unexpected errors to. An installed "
                + "Archaeopteryx has no console, so this is where a stack trace goes -- attach it to a bug report.");
        _error_log_item.addActionListener(e -> showErrorLog());
        _help_jmenu.addSeparator();
        _help_jmenu.add(_about_item = new JMenuItem("About"));
        customizeJMenuItem(_help_item);
        customizeJMenuItem(_website_item);
        customizeJMenuItem(_aptxjs_website_item);
        customizeJMenuItem(_references_item);
        customizeJMenuItem(_keyboard_shortcuts_item);
        customizeJMenuItem(_cheat_sheet_item);
        _cheat_sheet_item.setToolTipText("Every control panel button and checkbox, with the icon it draws and "
                + "what it does -- read off the live panel, so it always matches what is on screen. Saveable as "
                + "a PNG to print or pin up.");
        customizeJMenuItem(_about_item);
        _keyboard_shortcuts_item.setToolTipText("List the keyboard shortcuts for navigating and viewing trees");
        _references_item.setToolTipText("Main literature citations for the algorithms implemented in Archaeopteryx");
        _jmenubar.add(_help_jmenu);
    }

    void buildTypeMenu() {
        _type_menu = createMenu(TYPE_MENU_HEADER, getConfiguration());
        _type_menu.add(_rectangular_type_cbmi = new JCheckBoxMenuItem(MainFrame.RECTANGULAR_TYPE_CBMI_LABEL));
        _type_menu.add(_euro_type_cbmi = new JCheckBoxMenuItem(MainFrame.EURO_TYPE_CBMI_LABEL));
        _type_menu.add(_rounded_type_cbmi = new JCheckBoxMenuItem(MainFrame.ROUNDED_TYPE_CBMI_LABEL));
        _type_menu.add(_triangular_type_cbmi = new JCheckBoxMenuItem(MainFrame.TRIANGULAR_TYPE_CBMI_LABEL));
        _type_menu.add(_unrooted_type_cbmi = new JCheckBoxMenuItem(MainFrame.UNROOTED_TYPE_CBMI_LABEL));
        _type_menu.add(_circular_type_cbmi = new JCheckBoxMenuItem(MainFrame.CIRCULAR_TYPE_CBMI_LABEL));
        customizeCheckBoxMenuItem(_rectangular_type_cbmi, false);
        customizeCheckBoxMenuItem(_triangular_type_cbmi, false);
        customizeCheckBoxMenuItem(_euro_type_cbmi, false);
        customizeCheckBoxMenuItem(_rounded_type_cbmi, false);
        customizeCheckBoxMenuItem(_unrooted_type_cbmi, false);
        customizeCheckBoxMenuItem(_circular_type_cbmi, false);
        _triangular_type_cbmi.setToolTipText(
                "Draws clades as triangles; reads cleanly only with aligned tips, so selecting it switches this tab to "
                        + "Cladogram (C). Switch back to P for a near-clock tree.");
        _unrooted_type_cbmi.setToolTipText(MainFrame.USE_MOUSEWHEEL_SHIFT_TO_ROTATE);
        _circular_type_cbmi.setToolTipText(MainFrame.USE_MOUSEWHEEL_SHIFT_TO_ROTATE);
        initializeTypeMenu(getOptions());
        // _type_menu is not added to the menu bar; its items are folded into the Settings dialog.
    }

    void buildViewMenu() {
        _view_jmenu = createMenu("View", getConfiguration());
        _view_jmenu.setToolTipText("Tree properties and statistics, or the tree as phyloXML, Newick, or Nexus text");
        _view_jmenu.add(_tree_properties_item = new JMenuItem(TREE_PROPERTIES_LABEL));
        _tree_properties_item.setToolTipText("<html>Name, description and metadata of the tree (editable), plus "
                + "its statistics: file, structure, branch lengths, support values, annotation coverage, time "
                + "axis.<br><i>Also: double-click the tree's tab.</i></html>");
        _tree_properties_item.setAccelerator(
                KeyStroke.getKeyStroke(KeyEvent.VK_I, Toolkit.getDefaultToolkit().getMenuShortcutKeyMaskEx()));
        _view_jmenu.addSeparator();
        _view_jmenu.add(_view_as_XML_item = new JMenuItem("as phyloXML"));
        _view_jmenu.add(_view_as_NH_item = new JMenuItem("as Newick"));
        _view_jmenu.add(_view_as_nexus_item = new JMenuItem("as Nexus"));
        _view_as_XML_item.setToolTipText("The tree as phyloXML text, in a window with find, copy and save");
        _view_as_NH_item.setToolTipText("The tree as Newick text (support values as set under Settings > Files)");
        _view_as_nexus_item.setToolTipText("The tree as a Nexus file's text");
        _view_jmenu.addSeparator();
        _view_jmenu.add(_fit_to_window_item = new JMenuItem("Fit to Window"));
        _fit_to_window_item.setToolTipText("Zoom the tree to fit the window (also HOME / ESC)");
        _fit_to_window_item.setAccelerator(
                KeyStroke.getKeyStroke(KeyEvent.VK_0, Toolkit.getDefaultToolkit().getMenuShortcutKeyMaskEx()));
        _view_jmenu.add(_control_panel_item = new JMenuItem(HIDE_CONTROL_PANEL));
        _control_panel_item.setToolTipText("Give the tree the control panel's room, or bring the panel back; its "
                + "settings stay in force while it is hidden");
        _control_panel_item.setAccelerator(
                KeyStroke.getKeyStroke(KeyEvent.VK_B, Toolkit.getDefaultToolkit().getMenuShortcutKeyMaskEx()));
        _view_jmenu.add(_full_screen_item = new JMenuItem("Full Screen"));
        final String no_full_screen = fullScreen().refusal();
        _full_screen_item.setEnabled(no_full_screen == null);
        _full_screen_item.setToolTipText((no_full_screen != null) ? no_full_screen
                : "Only the tree, over the whole screen; Esc leaves it");
        _full_screen_item.setAccelerator(ForesterUtil.isMac()
                ? KeyStroke.getKeyStroke(KeyEvent.VK_F, InputEvent.CTRL_DOWN_MASK | InputEvent.META_DOWN_MASK)
                : KeyStroke.getKeyStroke(KeyEvent.VK_F11, 0));
        _view_jmenu.add(_clustergram_item = new JMenuItem("Clustergram"));
        _clustergram_item.setToolTipText("<html>One click: turn the tree into a clustergram — the dendrogram on the "
                + "left with its tips aligned, and the numeric per-tip fields as shared-scale heat-map columns beside it "
                + "(categorical fields as color strips), ordered by View → Order Matrix Columns.<br><i>Import "
                + "Metadata (CSV/TSV) first if the tree has no per-tip data yet.</i></html>");
        final JMenu order_menu = createMenu("Order Matrix Columns", getConfiguration());
        order_menu.setToolTipText("How this tab's heat-map matrix orders its columns (the other columns keep their "
                + "place)");
        final ButtonGroup order_group = new ButtonGroup();
        for (final MatrixColumnOrder.Mode m : MatrixColumnOrder.Mode.values()) {
            final JRadioButtonMenuItem item = new JRadioButtonMenuItem(m.label());
            item.setToolTipText(m.tooltip());
            order_group.add(item);
            order_menu.add(item);
            customizeRadioButtonMenuItem(item, m == MatrixColumnOrder.DEFAULT);
            _matrix_order_items.put(m, item);
        }
        _view_jmenu.add(order_menu);
        _view_jmenu.addSeparator();
        _view_jmenu.add(_find_next_hit_item = new JMenuItem("Find Next"));
        _find_next_hit_item.setToolTipText("Center the next search hit in the view");
        _find_next_hit_item.setAccelerator(
                KeyStroke.getKeyStroke(KeyEvent.VK_G, Toolkit.getDefaultToolkit().getMenuShortcutKeyMaskEx()));
        _view_jmenu.add(_find_prev_hit_item = new JMenuItem("Find Previous"));
        _find_prev_hit_item.setToolTipText("Center the previous search hit in the view");
        _find_prev_hit_item.setAccelerator(KeyStroke.getKeyStroke(KeyEvent.VK_G,
                Toolkit.getDefaultToolkit().getMenuShortcutKeyMaskEx() | InputEvent.SHIFT_DOWN_MASK));
        customizeJMenuItem(_tree_properties_item);
        customizeJMenuItem(_view_as_NH_item);
        customizeJMenuItem(_view_as_XML_item);
        customizeJMenuItem(_view_as_nexus_item);
        customizeJMenuItem(_fit_to_window_item);
        customizeJMenuItem(_control_panel_item);
        customizeJMenuItem(_full_screen_item);
        customizeJMenuItem(_clustergram_item);
        customizeJMenuItem(_find_next_hit_item);
        customizeJMenuItem(_find_prev_hit_item);
        _jmenubar.add(_view_jmenu);
    }

    void close() {
        if (_mainpanel != null) {
            _mainpanel.terminate();
        }
        if (_contentpane != null) {
            _contentpane.removeAll();
        }
        setVisible(false);
        dispose();
    }

    /** Tools -> "Node Style for Selected Nodes…": opens the {@link NodeStyleDialog} over the current found/selected
     *  set (search hits A/B + manual selection). Warns when nothing is selected. */
    void nodeStyleForSelectedNodes() {
        final TreePanel tp = _mainpanel.getCurrentTreePanel();
        if (tp == null) {
            return;
        }
        final Phylogeny phy = tp.getPhylogeny();
        if ((phy == null) || phy.isEmpty()) {
            return;
        }
        final List<PhylogenyNode> selected = tp.getFoundNodesAsListOfPhylogenyNodes();
        if ((selected == null) || selected.isEmpty()) {
            JOptionPane.showMessageDialog(this,
                    "No nodes are selected. Shift-click nodes in the tree, or use the Search field(s), then choose this again.",
                    "No Selection", JOptionPane.WARNING_MESSAGE);
            return;
        }
        new NodeStyleDialog(tp, selected, false).setVisible(true);
    }

    void colorRank() {
        if (_mainpanel.getCurrentTreePanel() == null) {
            return;
        }
        final TreePanel tp = _mainpanel.getCurrentTreePanel();
        final Phylogeny phy = tp.getPhylogeny();
        if ((phy == null) || phy.isEmpty() || (phy.getNumberOfExternalNodes() < 2)) {
            return;
        }
        final TaxonomicLineageService svc = TreePanelUtil.getDefaultLineageService();
        final RankSourcePanel chooser = new RankSourcePanel(phy, svc, initialTaxonSource(phy), null, 0);
        if (_last_clade_rank != null) {
            chooser.selectRank(_last_clade_rank);
        }
        final JPanel panel = stackedRows(new JLabel("Colorize subtrees by rank:"), chooser.rankBox(), new JLabel(" "),
                new JLabel("Taxa from:"), chooser.sourcePanel(), new JLabel(" "), chooser.writeLineagesBox());
        if (JOptionPane.showConfirmDialog(this, panel, "Colorize Subtrees via Taxonomic Rank",
                JOptionPane.OK_CANCEL_OPTION, JOptionPane.PLAIN_MESSAGE) != JOptionPane.OK_OPTION) {
            return;
        }
        final String r = chooser.selectedRank();
        if (ForesterUtil.isEmpty(r)) {
            return;
        }
        final TaxonSource source = chooser.selectedSource();
        final boolean write_lineages = chooser.isWriteLineages();
        _last_clade_rank = r;
        _last_taxon_source = source;
        // The chosen source decides whether anything is looked up: an online source fetches what its cache lacks
        // (off the EDT), the tree source never does. Either way the tree is colorized exactly once, afterwards.
        final SortedSet<String> unresolved = TreePanelUtil.unresolvedTipTaxa(phy, r, svc, source);
        if (source.isOnline() && !unresolved.isEmpty()) {
            new Thread(new OnlineTaxonResolver(this, "rank colorization (" + r + ")", unresolved, err -> {
                tp.pushUndoCheckpoint("Colorize by Rank"); // checkpoint at the actual (deferred) colorization
                final int kept = write_lineages ? tp.writeLineageMetadata() : 0;
                reportRankColorization(tp, r, source, tp.colorByRank(r, source), kept, err);
            })).start();
            return; // the background resolver colorizes and reports when done
        }
        tp.pushUndoCheckpoint("Colorize by Rank");
        final int kept = write_lineages ? tp.writeLineageMetadata() : 0;
        reportRankColorization(tp, r, source, tp.colorByRank(r, source), kept, null);
    }

    /** The source a rank dialog opens on: the one last chosen this session, else the tree's own annotations when the
     *  tree carries any rank, else the databases. */
    /** For tests: the source the rank dialogs open on next, as if it were the one chosen last. */
    void setLastTaxonSourceForTest(final TaxonSource s) {
        _last_taxon_source = s;
    }

    private TaxonSource initialTaxonSource(final Phylogeny phy) {
        return (_last_taxon_source != null) ? _last_taxon_source
                : TaxonSource.defaultFor(!AptxUtil.getRankCounts(phy).isEmpty());
    }

    /** The colorization's result dialog, with a "Show Report…" option that opens the per-tip audit. */
    private void reportRankColorization(final TreePanel tp, final String rank, final TaxonSource source,
                                        final int colorizations, final int lineages_kept, final String error) {
        if (colorizations > 0) {
            tp.setEdited(true);
        }
        final String title = "Taxonomy Rank-Colorization (" + rank + ")";
        final java.util.List<String> ranks = java.util.Collections.singletonList(rank);
        final String kept = lineagesKeptLine(lineages_kept);
        if (error != null) {
            resultDialog(title, "Colorized " + colorizations + " clade(s), but some taxa could not be resolved:\n"
                    + error + "\nTaxa from: " + source.getLabel() + "." + kept, JOptionPane.WARNING_MESSAGE, tp, ranks, source);
        } else if (colorizations > 0) {
            resultDialog(title, "Taxonomy colorization via " + rank + " completed:\n"
                    + ((colorizations > 1) ? ("colorized " + colorizations + " clades") : "colorized one clade")
                    + "\nTaxa from: " + source.getLabel() + "." + kept, JOptionPane.INFORMATION_MESSAGE, tp, ranks, source);
        } else {
            resultDialog(title, "Could not place any tip at rank \"" + rank + "\" from: " + source.getLabel() + ".\n"
                    + "The report lists every tip and why it stayed unplaced; try another rank or source." + kept,
                    JOptionPane.WARNING_MESSAGE, tp, ranks, source);
        }
    }

    /** The result-dialog line for the lineages written into the tree, or "" when none were. */
    static String lineagesKeptLine(final int tips) {
        return (tips > 0) ? ("\nWrote the looked-up lineage of " + tips + (tips == 1 ? " tip" : " tips")
                + " into the tree as metadata fields (ncbi:phylum \u2026 ncbi:species; undoable).") : "";
    }

    /**
     * A result dialog with the buttons "OK" and "Show Report…"; the latter opens the per-tip
     * {@link CladeAnnotationReport} for {@code ranks} from {@code source} (cache-only, nothing is changed).
     */
    private void resultDialog(final String title, final String message, final int type, final TreePanel tp,
                              final java.util.List<String> ranks, final TaxonSource source) {
        final String[] options = { "OK", "Show Report…" };
        final int choice = JOptionPane.showOptionDialog(this, message, title, JOptionPane.DEFAULT_OPTION, type, null,
                options, options[0]);
        if (choice == 1) {
            showCladeReport(tp, ranks, source, title + ": report");
        }
    }

    /** Opens the modeless per-tip report window for {@code ranks} from {@code source}. */
    void showCladeReport(final TreePanel tp, final java.util.List<String> ranks, final TaxonSource source,
                         final String title) {
        final CladeAnnotationReport report = CladeAnnotationReport.of(tp.getPhylogeny(), ranks,
                TreePanelUtil.getDefaultLineageService(), source);
        final ReportWindow w = new ReportWindow(this, title, report,
                getCurrentDir(DirectoryPreferences.Category.EXPORT),
                dir -> setCurrentDir(DirectoryPreferences.Category.EXPORT, dir));
        showViewerWindow(w);
    }

    /**
     * The Tools "Annotate Clades by Rank…" operation: pick a rank, a source and a mode (shaded boxes, named in the
     * legend or beside each box; bars; brackets), up to two more ranks as bar/bracket columns (nested outside the
     * first, or past the shaded boxes -- at the boxes' own rank too, where the column's label names each box),
     * resolve the tips (online off the EDT when the source says so), then
     * draw the bands.
     * Mirrors {@link #colorRank()} but renders {@link CladeBand}s instead of coloring branches.
     */
    void buildEditMenu() {
        _edit_jmenu = createMenu("Edit", getConfiguration()); // font handled like the sibling top-level menus
        _edit_jmenu.setToolTipText("Undo or redo the last tree edit");
        final int shortcut = Toolkit.getDefaultToolkit().getMenuShortcutKeyMaskEx(); // Cmd on macOS, Ctrl elsewhere
        _edit_jmenu.add(_undo_item = new JMenuItem("Undo"));
        _undo_item.setAccelerator(KeyStroke.getKeyStroke(KeyEvent.VK_Z, shortcut));
        customizeJMenuItem(_undo_item);
        _edit_jmenu.add(_redo_item = new JMenuItem("Redo"));
        _redo_item.setAccelerator(KeyStroke.getKeyStroke(KeyEvent.VK_Z, shortcut | InputEvent.SHIFT_DOWN_MASK));
        customizeJMenuItem(_redo_item);
        _jmenubar.add(_edit_jmenu);
        updateEditMenu();
    }

    /** Undo the current tab's last tree edit, then refresh the view + the Edit menu. */
    void undo() {
        if ((getCurrentTreePanel() != null) && getCurrentTreePanel().undo()) {
            syncSelectedTabTitleToTreeName();
            showWhole();
            getCurrentTreePanel().repaint();
            repaint();
        }
        updateEditMenu();
    }

    /** Re-apply the last undone edit, then refresh the view + the Edit menu. */
    void redo() {
        if ((getCurrentTreePanel() != null) && getCurrentTreePanel().redo()) {
            syncSelectedTabTitleToTreeName();
            showWhole();
            getCurrentTreePanel().repaint();
            repaint();
        }
        updateEditMenu();
    }

    /**
     * After an undo/redo restore, keep the selected tab's label in step with the (possibly reverted) tree name,
     * so a "Edit Tree Name and Description" rename and its undo cannot leave the tab and the tree name drifted.
     * When the restored name is empty (undoing the first naming of a previously-unnamed tree) the tab is
     * re-derived to the same never-empty placeholder it had at load -- the tree file's base name, else "[n]" --
     * rather than left showing the just-undone name (which the save-time backfill would otherwise persist).
     */
    private void syncSelectedTabTitleToTreeName() {
        final TreePanel tp = getCurrentTreePanel();
        if ((tp == null) || (tp.getPhylogeny() == null)) {
            return;
        }
        final MainPanel mp = getMainPanel();
        final String fallback = (tp.getTreeFile() != null) ? tp.getTreeFile().getName() : null;
        mp.setTitleOfSelectedTab(MainPanel.tabTitleFor(tp.getPhylogeny(), fallback,
                                                       mp.getTabbedPane().getSelectedIndex() + 1));
    }

    /** Syncs the Edit menu's enabled state + "Undo <op>"/"Redo <op>" labels to the current tab's history. */
    void updateEditMenu() {
        if (_undo_item == null) {
            return;
        }
        final TreePanel tp = (getMainPanel() != null) ? getMainPanel().getCurrentTreePanel() : null;
        final boolean can_undo = (tp != null) && tp.canUndo();
        final boolean can_redo = (tp != null) && tp.canRedo();
        _undo_item.setEnabled(can_undo);
        _undo_item.setText(can_undo ? ("Undo " + tp.undoLabel()) : "Undo");
        _redo_item.setEnabled(can_redo);
        _redo_item.setText(can_redo ? ("Redo " + tp.redoLabel()) : "Redo");
        updateRootingControls(tp);
    }

    private final Map<JMenuItem, String> _rooting_item_tooltips = new HashMap<>();

    /** Greys out what re-roots the current tree -- MAD-Root, Midpoint-Root, GSDIR and its NCBI-taxonomy variant --
     *  when it must not be re-rooted ({@link Rerooting#refusal}), with the reason as the tooltip. (The node menu's
     *  Root/Reroot reads the refusal itself as it is built.) Runs with every Edit-menu sync: tab switch, edit,
     *  undo/redo. */
    void updateRootingControls(final TreePanel tp) {
        final String why = (tp != null) ? tp.rerootRefusal() : null;
        for (final JMenuItem item : new JMenuItem[] { _mad_root_item, _midpoint_root_item, _gsdir_item,
                _gsdir_taxonomy_item }) {
            if (item != null) {
                if (!_rooting_item_tooltips.containsKey(item)) {
                    _rooting_item_tooltips.put(item, item.getToolTipText());
                }
                item.setEnabled(why == null);
                item.setToolTipText((why == null) ? _rooting_item_tooltips.get(item) : why);
            }
        }
        // Best Clock Root needs a root-to-tip clock plot on top (greyed with that reason; Archaeopteryx.js leaves its
        // entry out instead)
        if (_best_clock_root_item != null) {
            if (!_rooting_item_tooltips.containsKey(_best_clock_root_item)) {
                _rooting_item_tooltips.put(_best_clock_root_item, _best_clock_root_item.getToolTipText());
            }
            final String no_clock = (tp != null) ? tp.bestClockRootRefusal() : null;
            _best_clock_root_item.setEnabled(no_clock == null);
            _best_clock_root_item.setToolTipText(
                    (no_clock == null) ? _rooting_item_tooltips.get(_best_clock_root_item) : no_clock);
        }
    }

    /** Refreshes the menu-bar "Found / Selected: N" counter from the current tree's highlighted (found + selected)
     *  nodes; hides it when nothing is highlighted. Called from the found-set choke point
     *  ({@link ControlPanel#updateSearchHitNavigation()}), so it stays in sync with search / selection / prune / undo /
     *  tab change. Null-safe during construction/teardown. */
    void updateFoundSelectedCounter() {
        if (_found_selected_counter == null) {
            return;
        }
        final TreePanel tp = (getMainPanel() != null) ? getMainPanel().getCurrentTreePanel() : null;
        if (tp == null) {
            _found_selected_counter.setCounts(0, 0, 0, 0, false, null);
            return;
        }
        // distinct highlighted nodes = the union of the two found sets = a + b - both; derive it from the one
        // breakdown walk instead of a second getSearchHitCount() preorder pass.
        final int[] br = tp.foundSelectedBreakdown();
        final int total = (br[0] + br[1]) - br[2];
        // found-set 0 doubles as "Search A" and the manual selection; it holds Search-A hits only when box A has a
        // query -- otherwise its nodes are a manual selection (a search would have cleared them), so label them so.
        final ControlPanel cp = tp.getControlPanel();
        final boolean a_is_search = (cp != null) && (cp.getSearchTextField0() != null)
                && (cp.getSearchTextField0().getText() != null)
                && !cp.getSearchTextField0().getText().trim().isEmpty();
        // when the two boxes are combined (A AND/OR B), the result is one set in found-set 0 -- label it by the combine
        // mode instead of the per-box A/B breakdown (which would misreport A∩B/A∪B as box-A-only hits)
        final String combine_label = (cp != null) ? cp.searchCombineDescription() : null;
        _found_selected_counter.setCounts(total, br[0], br[1], br[2], a_is_search, combine_label);
    }

    /** One row of the Annotation Fields chooser: a field, its on/off box, its display role, the glyph shape a
     *  SYMBOL column uses, and the buttons that move it -- the ROW ORDER is the column / label order. */
    private static final class FieldRow {

        final String                                   _ref;
        final JCheckBox                                _on;
        final JComboBox<AnnotationColumns.Type>        _role;
        final JComboBox<AnnotationColumns.SymbolShape> _shape;
        final JButton                                  _up   = new JButton("↑");
        final JButton                                  _down = new JButton("↓");

        FieldRow(final String ref, final JCheckBox on, final JComboBox<AnnotationColumns.Type> role,
                final JComboBox<AnnotationColumns.SymbolShape> shape) {
            _ref = ref;
            _on = on;
            _role = role;
            _shape = shape;
            for (final JButton b : new JButton[] { _up, _down }) {
                b.setMargin(new java.awt.Insets(0, 4, 0, 4));
                b.setFocusable(false); // keep tabbing through the dialog on the fields, not the move buttons
            }
            _up.setToolTipText("move this field one place earlier");
            _down.setToolTipText("move this field one place later");
        }
    }

    /** The two buttons of the "Metadata Fields" chooser that tick, or untick, every field. */
    static final String METADATA_FIELDS_ALL  = "All";
    static final String METADATA_FIELDS_NONE = "None";

    /** Ticks or unticks every field of the chooser; a row's role and shape are left as they are. */
    private static void tickAllFieldRows(final List<FieldRow> rows, final boolean on) {
        for (final FieldRow r : rows) {
            r._on.setSelected(on);
        }
    }

    /**
     * Opens the "Metadata Fields" chooser: for every metadata field of the current tree, pick its ONE display
     * role -- a tip-aligned column (color strip / symbol / heat map / bar / stacked bar / pie / text) or the node's
     * own label -- plus the order the fields appear in, then applies the result to the current tree.
     * <p>
     * A field's role is exclusive, and that is what keeps a ten-property tree readable: the fields that carry the
     * figure become columns, and only the one or two that belong beside the name stay in the label. Fields not
     * shown as columns default to the label, which is what the "Properties" display option showed before this
     * chooser knew about labels -- so OK-ing an untouched dialog leaves the tree looking exactly as it did.
     */
    void chooseAnnotationFields() {
        if (_mainpanel.getCurrentTreePanel() == null) {
            return;
        }
        final TreePanel tp = _mainpanel.getCurrentTreePanel();
        final Phylogeny phy = tp.getPhylogeny();
        if ((phy == null) || phy.isEmpty()) {
            return;
        }
        // the label can show ANY field, so the inventory is the full user-visible property set -- broader than the
        // colorable refs, which drop the constant / per-tip-unique / internal-only fields a column cannot use
        final List<String> all_refs = TreePanelUtil.userVisiblePropertyRefs(phy);
        if (all_refs.isEmpty()) {
            JOptionPane.showMessageDialog(this,
                    "This tree has no metadata fields.\n"
                            + "Import a table (File → Import Metadata) or load a tree with metadata first.",
                    "No Metadata Fields", JOptionPane.INFORMATION_MESSAGE);
            return;
        }
        final List<String> colorable = PropertyColorScheme.colorableRefs(phy);
        // pre-select whatever is shown now (a column's type AND, for a SYMBOL column, its glyph shape)
        final Map<String, AnnotationColumns.Type> current = new HashMap<String, AnnotationColumns.Type>();
        final Map<String, AnnotationColumns.SymbolShape> current_shape = new HashMap<String, AnnotationColumns.SymbolShape>();
        boolean current_normalize = false; // the STACKED_BAR group shares one normalize flag
        boolean saw_stacked_spec = false;
        if (tp.getAnnotationColumnSpecs() != null) {
            for (final AnnotationColumns.ColumnSpec s : tp.getAnnotationColumnSpecs()) {
                current.put(s._ref, s._type);
                current_shape.put(s._ref, s._shape);
                if ((s._type == AnnotationColumns.Type.STACKED_BAR) && !saw_stacked_spec) {
                    current_normalize = s._normalized; // read the FIRST stacked field, matching how the merge takes it
                    saw_stacked_spec = true;
                }
            }
        }
        final List<String> label_refs = tp.getLabelPropertyRefs(); // null = the default: every non-column field
        // Row order: the columns as they are drawn, then the label fields as they are ordered, then the rest. The
        // dialog therefore opens in the order the user last set it to.
        final List<String> ordered = new ArrayList<String>();
        if (tp.getAnnotationColumnSpecs() != null) {
            for (final AnnotationColumns.ColumnSpec s : tp.getAnnotationColumnSpecs()) {
                if (all_refs.contains(s._ref) && !ordered.contains(s._ref)) {
                    ordered.add(s._ref);
                }
            }
        }
        if (label_refs != null) {
            for (final String r : label_refs) {
                if (all_refs.contains(r) && !ordered.contains(r)) {
                    ordered.add(r);
                }
            }
        }
        for (final String r : all_refs) {
            if (!ordered.contains(r)) {
                ordered.add(r);
            }
        }
        final DefaultListCellRenderer type_renderer = new DefaultListCellRenderer() {

            @Override
            public java.awt.Component getListCellRendererComponent(final JList<?> list, final Object value,
                    final int index, final boolean sel, final boolean focus) {
                super.getListCellRendererComponent(list, value, index, sel, focus);
                if (value instanceof AnnotationColumns.Type) {
                    setText(AnnotationColumns.label((AnnotationColumns.Type) value));
                }
                return this;
            }
        };
        final DefaultListCellRenderer shape_renderer = new DefaultListCellRenderer() {

            @Override
            public java.awt.Component getListCellRendererComponent(final JList<?> list, final Object value,
                    final int index, final boolean sel, final boolean focus) {
                super.getListCellRendererComponent(list, value, index, sel, focus);
                if (value instanceof AnnotationColumns.SymbolShape) {
                    setText(AnnotationColumns.shapeLabel((AnnotationColumns.SymbolShape) value));
                }
                return this;
            }
        };
        final List<FieldRow> rows = new ArrayList<FieldRow>();
        // the label selection the dialog OPENS with, so an untouched OK can leave the label side alone
        final List<String> opening_label_refs = new ArrayList<String>();
        // several fields set to "Stacked bar" MERGE into one segmented bar; this one flag governs that merged bar
        final JCheckBox normalize_cb = new JCheckBox("Normalize stacked bars to 100% (else absolute lengths)",
                current_normalize);
        final Runnable sync_normalize = () -> {
            boolean any_stacked = false;
            for (final FieldRow r : rows) {
                if (r._on.isSelected() && (r._role.getSelectedItem() == AnnotationColumns.Type.STACKED_BAR)) {
                    any_stacked = true;
                    break;
                }
            }
            normalize_cb.setEnabled(any_stacked);
        };
        for (final String ref : ordered) {
            final boolean is_column = current.containsKey(ref);
            // "all by default": a field that is not a column is in the label -- all of them, unless the user has
            // already narrowed the set. Deliberately independent of whether the "Properties" checkbox happens to be
            // on: the chooser shows the stored SELECTION, so opening it with properties hidden cannot lose it.
            final boolean in_label = !is_column && ((label_refs == null) || label_refs.contains(ref));
            final JCheckBox on = new JCheckBox(PropertyColorScheme.displayName(ref), is_column || in_label);
            final List<AnnotationColumns.Type> roles = AnnotationColumns.allowedTypes(phy, ref, colorable);
            // A column set earlier can have a type this field is no longer offered -- an annotation re-import can
            // turn a varied categorical field constant, which drops the colour roles. Keep the CURRENT type in the
            // model so the row still shows what is actually drawn instead of silently reading as something else.
            if (is_column && (current.get(ref) != null) && !roles.contains(current.get(ref))) {
                roles.add(current.get(ref));
            }
            final JComboBox<AnnotationColumns.Type> role = new JComboBox<AnnotationColumns.Type>(
                    roles.toArray(new AnnotationColumns.Type[0]));
            role.setRenderer(type_renderer);
            role.setSelectedItem(is_column ? current.get(ref) : AnnotationColumns.Type.LABEL);
            // the glyph-shape picker is only meaningful for a SYMBOL column, so it is enabled only then
            final JComboBox<AnnotationColumns.SymbolShape> shape = new JComboBox<AnnotationColumns.SymbolShape>(
                    AnnotationColumns.SymbolShape.values());
            shape.setRenderer(shape_renderer);
            shape.setSelectedItem(current_shape.containsKey(ref) ? current_shape.get(ref)
                    : AnnotationColumns.SymbolShape.CIRCLE);
            shape.setEnabled(role.getSelectedItem() == AnnotationColumns.Type.SYMBOL);
            role.addActionListener(e -> {
                shape.setEnabled(role.getSelectedItem() == AnnotationColumns.Type.SYMBOL);
                sync_normalize.run();
            });
            on.addActionListener(e -> sync_normalize.run());
            rows.add(new FieldRow(ref, on, role, shape));
            if (in_label) {
                opening_label_refs.add(ref);
            }
        }
        final JPanel panel = new JPanel(new GridLayout(0, 4, 10, 3));
        final boolean[] moved = { false }; // did the user move a row with the arrows? (Manual decides on it)
        final Runnable relayout = () -> {
            panel.removeAll();
            panel.add(new JLabel("Field"));
            panel.add(new JLabel("Show as"));
            panel.add(new JLabel("Symbol shape"));
            panel.add(new JLabel("Order"));
            for (int i = 0; i < rows.size(); ++i) {
                final FieldRow r = rows.get(i);
                r._up.setEnabled(i > 0);
                r._down.setEnabled(i < (rows.size() - 1));
                // flow, not grid: the two little arrows should size to their content instead of stretching to a
                // quarter of the dialog's width
                final JPanel move = new JPanel(new java.awt.FlowLayout(java.awt.FlowLayout.LEFT, 4, 0));
                move.add(r._up);
                move.add(r._down);
                panel.add(r._on);
                panel.add(r._role);
                panel.add(r._shape);
                panel.add(move);
            }
            panel.revalidate();
            panel.repaint();
        };
        for (final FieldRow r : rows) {
            r._up.addActionListener(e -> moved[0] |= moveFieldRow(rows, r, -1, relayout));
            r._down.addActionListener(e -> moved[0] |= moveFieldRow(rows, r, 1, relayout));
        }
        relayout.run();
        sync_normalize.run(); // enable the normalize checkbox only when a Stacked bar column is actually selected
        final JScrollPane sp = new JScrollPane(panel);
        sp.setPreferredSize(new java.awt.Dimension(600, Math.min(440, 50 + (rows.size() * 30))));
        // "All" and "None" tick or untick every field at once and leave the dialog open, as in archaeopteryx.js
        // (Christian, 2026-12-04): a tree with dozens of fields is otherwise cleared one click at a time. A field's
        // role stays as its row has it, so "All" brings each field back as what it was set to be shown as.
        final JButton all_on = new JButton(METADATA_FIELDS_ALL);
        all_on.setName("metadata-fields-all");
        all_on.setToolTipText("Tick every field: each is shown as its row says");
        final JButton all_off = new JButton(METADATA_FIELDS_NONE);
        all_off.setName("metadata-fields-none");
        all_off.setToolTipText("Untick every field: none is shown");
        all_on.addActionListener(e -> {
            tickAllFieldRows(rows, true);
            sync_normalize.run();
        });
        all_off.addActionListener(e -> {
            tickAllFieldRows(rows, false);
            sync_normalize.run();
        });
        final JPanel all_none = new JPanel(new java.awt.FlowLayout(java.awt.FlowLayout.LEFT, 6, 0));
        all_none.add(all_on);
        all_none.add(all_off);
        final JPanel content = new JPanel(new java.awt.BorderLayout(0, 6));
        content.add(all_none, java.awt.BorderLayout.NORTH);
        content.add(sp, java.awt.BorderLayout.CENTER);
        content.add(normalize_cb, java.awt.BorderLayout.SOUTH);
        if (JOptionPane.showConfirmDialog(this, content, "Metadata Fields", JOptionPane.OK_CANCEL_OPTION,
                JOptionPane.PLAIN_MESSAGE) != JOptionPane.OK_OPTION) {
            return;
        }
        final List<AnnotationColumns.ColumnSpec> specs = new ArrayList<AnnotationColumns.ColumnSpec>();
        final List<String> new_label_refs = new ArrayList<String>();
        for (final FieldRow r : rows) {
            if (!r._on.isSelected()) {
                continue;
            }
            final AnnotationColumns.Type t = (AnnotationColumns.Type) r._role.getSelectedItem();
            if (t == AnnotationColumns.Type.LABEL) {
                new_label_refs.add(r._ref);
            }
            else if (t == AnnotationColumns.Type.SYMBOL) {
                specs.add(new AnnotationColumns.ColumnSpec(r._ref, t,
                        (AnnotationColumns.SymbolShape) r._shape.getSelectedItem()));
            }
            else if (t == AnnotationColumns.Type.STACKED_BAR) {
                specs.add(new AnnotationColumns.ColumnSpec(r._ref, t, normalize_cb.isSelected()));
            }
            else {
                specs.add(new AnnotationColumns.ColumnSpec(r._ref, t));
            }
        }
        // a MOVE that changed the matrix order wins and makes the tab Manual; otherwise the tab's mode re-orders the
        // matrix (placing any newly added fields) -- see MatrixColumnOrder.resolveEdited
        final MatrixColumnOrder.Resolved resolved = MatrixColumnOrder.resolveEdited(specs, moved[0],
                tp.getMatrixColumnOrder(), tp.getPhylogeny());
        tp.setAnnotationColumns(resolved.specs());
        // records the mode; for a sorting mode it re-derives the order, which comes out identical because no mode
        // depends on the order its columns arrive in (MANUAL never re-sorts at all)
        tp.setMatrixColumnOrder(resolved.mode());
        syncMatrixColumnOrderMenu();
        tp.setLabelPropertyRefs(new_label_refs);
        // Picking a label field has to actually SHOW it -- the "Properties" checkbox is off by default, so without
        // this the chooser would silently do nothing. Only an ADDED field counts: opening the chooser to add a
        // COLUMN necessarily drops that field from the label set, and losing a label field must never be what turns
        // the tip labels on.
        boolean added_label_field = false;
        for (final String ref : new_label_refs) {
            if (!opening_label_refs.contains(ref)) {
                added_label_field = true;
                break;
            }
        }
        if (added_label_field && (getControlPanel() != null) && !getControlPanel().isShowProperties()) {
            getControlPanel().setCheckbox(DisplayOption.SHOW_PROPERTIES, true);
        }
        tp.setEdited(true);
        getControlPanel().fitWidth(); // reveal the columns even when they extend past the current width
        tp.repaint();
        repaint();
    }

    /** Moves {@code row} by {@code delta} places within {@code rows} and, if it actually moved, relays out. */
    /** Moves a chooser row one place; true when it moved (a row already at the edge does not). */
    private static boolean moveFieldRow(final List<FieldRow> rows, final FieldRow row, final int delta,
            final Runnable relayout) {
        if (moveInList(rows, row, delta)) {
            relayout.run();
            return true;
        }
        return false;
    }

    /**
     * Moves {@code item} {@code delta} places within {@code list}, returning whether it moved. A no-op (returning
     * false) when the item is not in the list or the move would run off either end -- which is what makes the
     * first row's "up" and the last row's "down" harmless even if they are somehow clicked while disabled.
     */
    static <T> boolean moveInList(final List<T> list, final T item, final int delta) {
        final int i = list.indexOf(item);
        final int j = i + delta;
        if ((i < 0) || (j < 0) || (j >= list.size()) || (delta == 0)) {
            return false;
        }
        list.remove(i);
        list.add(j, item);
        return true;
    }

    /**
     * A one-column form whose rows each keep their OWN height and span the dialog's width, 2 px apart. A
     * {@code GridLayout(0, 1)} gives every row the height of the tallest: once the three-line "Taxa from" panel
     * joined them (0.11.179), every one of Annotate Clades by Rank's 23 rows was 57-63 px tall and the dialog
     * 608 x 1443 px -- taller than a laptop screen, OK and Cancel below its edge (422 x 538 px before).
     */
    static JPanel stackedRows(final java.awt.Component... rows) {
        final JPanel p = new JPanel(new java.awt.GridBagLayout());
        final java.awt.GridBagConstraints c = new java.awt.GridBagConstraints();
        c.gridx = 0;
        c.weightx = 1;
        c.fill = java.awt.GridBagConstraints.HORIZONTAL;
        c.anchor = java.awt.GridBagConstraints.WEST;
        for (int i = 0; i < rows.length; ++i) {
            c.gridy = i;
            c.insets = new java.awt.Insets((i == 0) ? 0 : 2, 0, 0, 0);
            p.add(rows[i], c);
        }
        return p;
    }

    void labelCladesByRank() {
        if (_mainpanel.getCurrentTreePanel() == null) {
            return;
        }
        final TreePanel tp = _mainpanel.getCurrentTreePanel();
        final Phylogeny phy = tp.getPhylogeny();
        if ((phy == null) || phy.isEmpty() || (phy.getNumberOfExternalNodes() < 2)) {
            return;
        }
        final TaxonomicLineageService svc = TreePanelUtil.getDefaultLineageService();
        // The rank chooser's entries state what the CHOSEN source places; changing the source rebuilds them, so
        // the number read in the chooser is the number the annotation will deliver -- no second prompt.
        final RankSourcePanel chooser = new RankSourcePanel(phy, svc, initialTaxonSource(phy),
                tp.hasCladeBands() ? CLADE_LEVEL_CLEAR : null, 2);
        final JComboBox<String> rank_box = chooser.rankBox();
        preselectCladeRank(chooser, _last_clade_rank, cladeRankToPreselect(tp));
        // Levels 2 and 3: optional extra ranks, drawn as nested bar/bracket columns outside the first -- or past the
        // shaded boxes, when the main rank is boxes (Christian, 2026-11-04, "go, box + two"). Each entry has its own
        // label angle -- an outer rank has few, long names worth reading straight, inner ones must stay narrow. Which
        // rank ends up where is NOT taken from this order: CladeLevel.order sorts them finest-first.
        final JComboBox<String> rank_box_2 = chooser.extraRankBoxes().get(0);
        final JComboBox<String> rank_box_3 = chooser.extraRankBoxes().get(1);
        final JRadioButton boxes_rb = new JRadioButton("Shaded boxes (behind the clades)", true);
        final JRadioButton bars_rb = new JRadioButton("Bars + labels (at the right edge)");
        final JRadioButton brackets_rb = new JRadioButton("Brackets ] + labels (black & white, no legend)");
        final ButtonGroup bg = new ButtonGroup();
        bg.add(boxes_rb);
        bg.add(bars_rb);
        bg.add(brackets_rb);
        // shaded boxes name their clades in the legend, or beside each box (Christian, 2026-10-31, "like the JS does")
        final JRadioButton names_legend_rb = new JRadioButton("    named in the legend", !tp.isCladeBoxLabels());
        final JRadioButton names_label_rb = new JRadioButton("    named beside each box", tp.isCladeBoxLabels());
        final ButtonGroup names_bg = new ButtonGroup();
        names_bg.add(names_legend_rb);
        names_bg.add(names_label_rb);
        // a bar/bracket over a single-tip clade is a degenerate one-row stub; skip those by default (Bars/Brackets
        // only -- a shaded box over one tip is a harmless soft highlight, so Boxes ignore this)
        final JCheckBox skip_singletons_cb = new JCheckBox("Skip single-member clades", true);
        skip_singletons_cb.setToolTipText(
                "Don't draw a bar/bracket for a taxon represented by a single tip (applies to Bars and Brackets).");
        // label angle for Bars/Brackets (root-left layout): Horizontal / Diagonal avoid the overlap the compact
        // Vertical labels cause when small clades sit close together
        final JComboBox<TreePanel.CLADE_LABEL_ANGLE> angle_box = cladeLabelAngleBox();
        final JComboBox<TreePanel.CLADE_LABEL_ANGLE> angle_box_2 = cladeLabelAngleBox();
        final JComboBox<TreePanel.CLADE_LABEL_ANGLE> angle_box_3 = cladeLabelAngleBox();
        // The extra levels' style. With Shaded boxes as the main rank they are bar or bracket columns past the boxes
        // (the boxes stay ONE level: the wash is alpha-composited, so nesting one inside another paints the product
        // of two washes -- darker than either, and no longer the colour its legend row claims); with Bars or
        // Brackets they follow the main rank's style, as they always did.
        final JRadioButton extra_bars_rb = new JRadioButton("    ...drawn as bars", true);
        final JRadioButton extra_brackets_rb = new JRadioButton("    ...drawn as brackets ]");
        final ButtonGroup extra_bg = new ButtonGroup();
        extra_bg.add(extra_bars_rb);
        extra_bg.add(extra_brackets_rb);
        final String same_rank_tip = "A column at the boxes' own rank names each box: the names choice does not apply.";
        final java.awt.event.ActionListener syncBarBracket = e -> {
            final boolean columns_main = bars_rb.isSelected() || brackets_rb.isSelected();
            final boolean two = !CLADE_LEVEL_NONE.equals(rank_box_2.getSelectedItem());
            final boolean three = !CLADE_LEVEL_NONE.equals(rank_box_3.getSelectedItem());
            skip_singletons_cb.setEnabled(columns_main || two || three); // any bar/bracket column
            // a column at the boxes' own rank (genus boxes + genus brackets) names each box: the names choice is moot
            final boolean same_rank = boxes_rb.isSelected() && extraLevelSharesMainRank(chooser);
            names_legend_rb.setEnabled(boxes_rb.isSelected() && !same_rank);
            names_label_rb.setEnabled(boxes_rb.isSelected() && !same_rank);
            names_legend_rb.setToolTipText(same_rank ? same_rank_tip : null);
            names_label_rb.setToolTipText(same_rank ? same_rank_tip : null);
            angle_box.setEnabled(columns_main); // bars and brackets only: a box's name is read straight, as the JS draws it
            angle_box_2.setEnabled(two);
            angle_box_3.setEnabled(three);
            if (columns_main) { // the extra levels follow the main rank's style
                (bars_rb.isSelected() ? extra_bars_rb : extra_brackets_rb).setSelected(true);
            }
            extra_bars_rb.setEnabled(boxes_rb.isSelected() && (two || three));
            extra_brackets_rb.setEnabled(boxes_rb.isSelected() && (two || three));
        };
        rank_box.addActionListener(syncBarBracket);
        rank_box_2.addActionListener(syncBarBracket);
        rank_box_3.addActionListener(syncBarBracket);
        boxes_rb.addActionListener(syncBarBracket);
        bars_rb.addActionListener(syncBarBracket);
        brackets_rb.addActionListener(syncBarBracket);
        syncBarBracket.actionPerformed(null); // Boxes is the default selection
        final JCheckBox write_cb = new JCheckBox("Also write the clade taxa into the tree (rank + NCBI id; undoable)",
                false);
        final JCheckBox overwrite_cb = new JCheckBox("    ...overwriting existing internal-node taxonomies", false);
        final JCheckBox report_only_cb = new JCheckBox(
                "Report only: list every tip's taxon and its source, draw and write nothing", false);
        report_only_cb.setToolTipText("Opens the per-tip report (the taxon, where it came from, conflicts with the"
                + " tree, why a tip stayed unplaced) without changing the drawing or the tree.");
        // "stop drawing" has no rank to write or report, so those options are meaningless with it selected -- grey
        // them out rather than accept the contradiction and drop it silently
        final java.awt.event.ActionListener syncWrite = e -> {
            final boolean removing = CLADE_LEVEL_CLEAR.equals(rank_box.getSelectedItem());
            write_cb.setEnabled(!removing);
            overwrite_cb.setEnabled(!removing);
            report_only_cb.setEnabled(!removing);
        };
        rank_box.addActionListener(syncWrite);
        syncWrite.actionPerformed(null);
        final JPanel panel = stackedRows(new JLabel("Annotate clades by rank:"), rank_box, angle_box, new JLabel(" "),
                new JLabel("Taxa from:"), chooser.sourcePanel(), new JLabel(" "),
                new JLabel("Show as:"), boxes_rb, names_legend_rb, names_label_rb, bars_rb, brackets_rb,
                skip_singletons_cb, new JLabel(" "),
                new JLabel("Additional nested levels (bar / bracket columns, the finest nearest the tips):"), rank_box_2,
                angle_box_2, rank_box_3, angle_box_3, extra_bars_rb, extra_brackets_rb, new JLabel(" "),
                write_cb, overwrite_cb, chooser.writeLineagesBox(), report_only_cb);
        if (JOptionPane.showConfirmDialog(this, panel, "Annotate Clades by Rank", JOptionPane.OK_CANCEL_OPTION,
                JOptionPane.PLAIN_MESSAGE) != JOptionPane.OK_OPTION) {
            return;
        }
        if (chooser.isFirstEntrySelected()) {
            // "remove" wins over every other control in the dialog -- there is no rank to draw or report. The write
            // checkboxes are disabled while this entry is selected, so nothing is silently dropped here.
            // the room the marks took is given back -- only when they took some (bars, brackets, named boxes; boxes
            // named in the legend take none): re-fitting otherwise would throw away the user's zoom for nothing
            final boolean reserved = tp.cladeMarksReserveRoom();
            tp.clearCladeBands();
            if (reserved) {
                refitForCladeMarks(tp);
            }
            tp.repaint();
            repaint();
            return;
        }
        final boolean write = write_cb.isSelected();
        final boolean overwrite = write && overwrite_cb.isSelected();
        final boolean skip_singletons = skip_singletons_cb.isSelected();
        final boolean report_only = report_only_cb.isSelected();
        final String r = chooser.selectedRank();
        if (ForesterUtil.isEmpty(r)) {
            return;
        }
        final TaxonSource source = chooser.selectedSource();
        final boolean write_lineages = chooser.isWriteLineages() && !report_only;
        _last_clade_rank = r; // remember for the next invocation's pre-selection
        _last_taxon_source = source;
        final TreePanel.CLADE_VIS mode = bars_rb.isSelected() ? TreePanel.CLADE_VIS.BARS
                : brackets_rb.isSelected() ? TreePanel.CLADE_VIS.BRACKETS : TreePanel.CLADE_VIS.BOXES;
        // the extra levels are always columns: the main rank's style, or the chosen one past shaded boxes
        final TreePanel.CLADE_VIS column_style = (mode != TreePanel.CLADE_VIS.BOXES) ? mode
                : extra_brackets_rb.isSelected() ? TreePanel.CLADE_VIS.BRACKETS : TreePanel.CLADE_VIS.BARS;
        final boolean box_labels = names_label_rb.isSelected();
        final List<CladeLevel.Spec> specs = new ArrayList<>();
        specs.add(new CladeLevel.Spec(r, (TreePanel.CLADE_LABEL_ANGLE) angle_box.getSelectedItem(), mode));
        addCladeLevelSpec(specs, chooser.selectedExtraRank(0), angle_box_2, column_style);
        addCladeLevelSpec(specs, chooser.selectedExtraRank(1), angle_box_3, column_style);
        // An online source looks up what its cache lacks, over EVERY rank asked for (a tree annotated at family only
        // resolves family offline; the extra levels would otherwise silently draw nothing). The tree source never
        // looks anything up.
        final SortedSet<String> unresolved = new java.util.TreeSet<>();
        for (final CladeLevel.Spec spec : specs) {
            unresolved.addAll(TreePanelUtil.unresolvedTipTaxa(phy, spec.getRank(), svc, source));
        }
        if (source.isOnline() && !unresolved.isEmpty()) {
            new Thread(new OnlineTaxonResolver(this, "clade bands (" + r + ")", unresolved,
                    err -> reportCladeBands(tp, r, specs, mode, box_labels, write, overwrite, write_lineages,
                                            skip_singletons, source, report_only, err))).start();
            return;
        }
        reportCladeBands(tp, r, specs, mode, box_labels, write, overwrite, write_lineages, skip_singletons, source,
                         report_only, null);
    }

    /** The rank the dialog's main chooser falls back to: the shaded boxes' rank when boxes are drawn (the main rank's
     *  default style is boxes, so reopening on "family boxes + genus brackets" must not offer genus), else the finest
     *  column's; null without marks. */
    static String cladeRankToPreselect(final TreePanel tp) {
        if (tp.cladeBoxRank() != null) {
            return tp.cladeBoxRank();
        }
        final List<String> columns = tp.cladeColumnRanks();
        return columns.isEmpty() ? null : columns.get(0);
    }

    /** How the report names the column marks of {@code specs}: "bar(s)", "bracket(s)", or both when the columns mix
     *  (only a figure can ask for that; the dialog gives every column one style). */
    static String cladeColumnKind(final List<CladeLevel.Spec> specs) {
        boolean bars = false, brackets = false;
        for (final CladeLevel.Spec spec : specs) {
            bars |= spec.getStyle() == TreePanel.CLADE_VIS.BARS;
            brackets |= spec.getStyle() == TreePanel.CLADE_VIS.BRACKETS;
        }
        return (bars && brackets) ? "bar(s) and bracket(s)" : brackets ? "bracket(s)" : "bar(s)";
    }

    /** Re-fits the depth axis after the clade marks' room changed: the height in a root-top/bottom tree (where the
     *  marks run along the bottom), else the width (the radial layouts re-derive their radius from it too). */
    private void refitForCladeMarks(final TreePanel tp) {
        if (tp.isVerticalOrientation()) {
            tp.getControlPanel().fitHeight();
        }
        else {
            tp.getControlPanel().fitWidth();
        }
    }

    private static String[] itemsOf(final JComboBox<String> box) {
        final String[] out = new String[box.getItemCount()];
        for (int i = 0; i < out.length; ++i) {
            out[i] = box.getItemAt(i);
        }
        return out;
    }

    /** The chosen ranks, quoted, for a message: {@code "order", "class", "phylum"}. */
    private static String ranksOf(final List<CladeLevel.Spec> specs) {
        final StringBuilder sb = new StringBuilder();
        for (final CladeLevel.Spec spec : specs) {
            sb.append((sb.length() == 0) ? "" : ", ").append('"').append(spec.getRank()).append('"');
        }
        return sb.toString();
    }

    /** Appends one optional nested level, if its rank chooser is set to something other than "(none)". */
    private static void addCladeLevelSpec(final List<CladeLevel.Spec> specs, final String rank,
                                          final JComboBox<TreePanel.CLADE_LABEL_ANGLE> angle_box,
                                          final TreePanel.CLADE_VIS style) {
        if (!ForesterUtil.isEmpty(rank)) {
            specs.add(new CladeLevel.Spec(rank, (TreePanel.CLADE_LABEL_ANGLE) angle_box.getSelectedItem(), style));
        }
    }

    /** Whether an extra-level chooser names the main chooser's rank (case aside): a column at the shaded boxes' own
     *  rank, whose label names each box. False while the main chooser is on its "remove" entry. */
    static boolean extraLevelSharesMainRank(final RankSourcePanel chooser) {
        final String main = chooser.isFirstEntrySelected() ? null : chooser.selectedRank();
        if (ForesterUtil.isEmpty(main)) {
            return false;
        }
        for (int i = 0; i < chooser.extraRankBoxes().size(); ++i) {
            if (main.equalsIgnoreCase(chooser.selectedExtraRank(i))) {
                return true;
            }
        }
        return false;
    }

    /** A taxon-label angle chooser for one clade level (they all read the same, so they are built the same way). */
    private static JComboBox<TreePanel.CLADE_LABEL_ANGLE> cladeLabelAngleBox() {
        final JComboBox<TreePanel.CLADE_LABEL_ANGLE> box = new JComboBox<>(TreePanel.CLADE_LABEL_ANGLE.values());
        box.setToolTipText("Angle of this level's bar/bracket taxon labels (root-left layout). Vertical is the most"
                + " compact; Horizontal reads best but is the widest -- use it for an outer rank with few names.");
        box.setRenderer(new DefaultListCellRenderer() {

            @Override
            public java.awt.Component getListCellRendererComponent(final JList<?> list, final Object value,
                    final int index, final boolean sel, final boolean focus) {
                super.getListCellRendererComponent(list, value, index, sel, focus);
                if (value == TreePanel.CLADE_LABEL_ANGLE.VERTICAL) {
                    setText("    Labels: Vertical (90°)");
                }
                else if (value == TreePanel.CLADE_LABEL_ANGLE.DIAGONAL) {
                    setText("    Labels: Diagonal (45°)");
                }
                else if (value == TreePanel.CLADE_LABEL_ANGLE.HORIZONTAL) {
                    setText("    Labels: Horizontal");
                }
                return this;
            }
        });
        return box;
    }

    /**
     * What the Annotate Clades chooser opens on: the rank last used this session, else the rank DRAWN as the main
     * rank, else the chooser's own choice -- the joint default ({@link RankSourcePanel#defaultRank}), as Colorize
     * Subtrees opens. Never the "remove" entry.
     */
    static void preselectCladeRank(final RankSourcePanel chooser, final String last_rank, final String drawn_rank) {
        final JComboBox<String> box = chooser.rankBox();
        final String[] items = itemsOf(box);
        int idx = AptxUtil.indexOfRank(items, last_rank);
        if (idx < 0) {
            idx = AptxUtil.indexOfRank(items, drawn_rank);
        }
        if (idx < 0) {
            idx = box.getSelectedIndex();
            if ((idx < 0) || CLADE_LEVEL_CLEAR.equals(items[idx])) {
                idx = cladeRankPreselectIndex(items, null, null);
            }
        }
        if (items.length > 0) {
            box.setSelectedIndex(idx);
        }
    }

    /**
     * The entry the level-1 rank chooser falls back on: the rank last used this session, else the rank currently
     * DRAWN, else the first real rank.
     * <p>
     * The last clause is the point. {@link #CLADE_LEVEL_CLEAR} sits at index 0 whenever there are annotations to
     * remove, so falling back to "index 0" would open the dialog with a DESTRUCTIVE action pre-selected -- press
     * OK expecting to confirm a rank and the annotations are gone. A default must never be the destructive choice.
     */
    static int cladeRankPreselectIndex(final String[] choices, final String last_rank, final String drawn_rank) {
        if ((choices == null) || (choices.length == 0)) {
            return 0;
        }
        int idx = AptxUtil.indexOfRank(choices, last_rank);
        if (idx < 0) {
            idx = AptxUtil.indexOfRank(choices, drawn_rank);
        }
        if (idx < 0) {
            idx = CLADE_LEVEL_CLEAR.equals(choices[0]) ? Math.min(1, choices.length - 1) : 0;
        }
        return idx;
    }

    /**
     * @param rank        the PRIMARY rank -- the one the "write into the tree" option and the dialog titles use; the
     *                    nested extra levels in {@code specs} are display-only
     * @param write_lineages write every tip's looked-up lineage into the tree as {@code ncbi:<rank>} fields
     * @param source      where each tip's taxon is taken from
     * @param report_only open the per-tip report and change nothing (no drawing, no write)
     */
    private void reportCladeBands(final TreePanel tp, final String rank, final List<CladeLevel.Spec> specs,
                                  final TreePanel.CLADE_VIS mode, final boolean box_labels, final boolean write,
                                  final boolean overwrite,
                                  final boolean write_lineages, final boolean skip_singletons,
                                  final TaxonSource source, final boolean report_only, final String error) {
        final java.util.List<String> asked = new ArrayList<>();
        for (final CladeLevel.Spec spec : specs) {
            asked.add(spec.getRank());
        }
        final String title = "Annotate Clades by Rank (" + rank + ")";
        if (report_only) {
            if (error != null) {
                JOptionPane.showMessageDialog(this, "Some taxa could not be resolved:\n" + error, title,
                        JOptionPane.WARNING_MESSAGE);
            }
            showCladeReport(tp, asked, source, title + ": report");
            return;
        }
        int wrote = 0;
        int kept = 0;
        if (write || write_lineages) {
            tp.pushUndoCheckpoint("Annotate Clade Taxa"); // a tree-data mutation -> ONE checkpoint before writing
            // the lineages first: a tip's new ncbi: fields are its own identity, which the clade-taxon writer reads
            kept = write_lineages ? tp.writeLineageMetadata() : 0;
            wrote = write ? tp.writeCladeTaxonomiesByRank(rank, overwrite, source) : 0;
        }
        // the tab's naming choice goes in with the levels it names (they build the legend from it) -- set here, not as
        // the dialog closed: an online lookup runs first, and every paint in between drew the OLD marks the new way
        final boolean reserved = tp.cladeMarksReserveRoom();
        if (mode == TreePanel.CLADE_VIS.BOXES) { // bars and brackets leave the boxes' choice as it was, for next time
            tp.setCladeBoxLabels(box_labels);
        }
        final int n = tp.setCladeLevels(specs, mode, skip_singletons, source);
        if (n > 0) {
            tp.setEdited(true);
        }
        // bars, brackets and named boxes take room past the labels (boxes named in the legend sit within the tree):
        // fit so they are visible without the user having to press "W" -- and give the room back when the marks
        // that took it are replaced by ones that take none
        if (reserved || tp.cladeMarksReserveRoom()) {
            refitForCladeMarks(tp);
        }
        // the ranks as DRAWN -- finest first (nearest the tips), which is not necessarily the order they were picked:
        // the shaded boxes' rank, and the columns' (a rank once, when a column shares the boxes' rank)
        final List<String> drawn_ranks = tp.cladeLevelRanks();
        final String box_rank = tp.cladeBoxRank();
        final List<String> column_ranks = tp.cladeColumnRanks();
        final StringBuilder msg = new StringBuilder("Drew ");
        if (box_rank != null) {
            msg.append(tp.drawnCladeBoxCount()).append(" shaded clade box(es) at rank \"").append(box_rank).append('"');
        }
        if (!column_ranks.isEmpty()) {
            msg.append((box_rank != null) ? " and " : "").append(tp.drawnCladeColumnCount()).append(" clade ")
                    .append(cladeColumnKind(specs))
                    .append((column_ranks.size() > 1) ? " across " + column_ranks.size() + " levels, rank " : " at rank ")
                    .append("\"").append(String.join("\" inside \"", column_ranks)).append('"');
        }
        if ((box_rank == null) && column_ranks.isEmpty()) {
            msg.append("no clade mark");
        }
        msg.append('.');
        if (column_ranks.size() > 1) {
            msg.append("\nThe finest rank is drawn nearest the tips, the broadest outermost.");
        }
        if ((box_rank != null) && AptxUtil.containsIgnoreCase(column_ranks, box_rank)) {
            msg.append("\nThe ").append((tp.getCladeBandsMode() == TreePanel.CLADE_VIS.BARS) ? "bars" : "brackets")
                    .append(" at rank \"").append(box_rank).append("\" name the boxes.");
        }
        msg.append("\nTaxa from: ").append(source.getLabel()).append('.');
        // a rank that placed nothing is not drawn and not counted above -- say so rather than let the user wonder
        // why they asked for three columns and got two
        final List<String> missing = new ArrayList<>();
        for (final CladeLevel.Spec spec : specs) {
            if (!AptxUtil.containsIgnoreCase(drawn_ranks, spec.getRank())
                    && !AptxUtil.containsIgnoreCase(missing, spec.getRank())) {
                missing.add(spec.getRank());
            }
        }
        if (!missing.isEmpty()) {
            msg.append("\nNo clade could be placed at ").append(missing.size() == 1 ? "rank " : "ranks ")
                    .append(String.join(", ", missing)).append(", so ")
                    .append(missing.size() == 1 ? "that level was" : "those levels were").append(" not drawn.");
        }
        if (write) {
            msg.append("\nWrote a taxonomy onto ").append(wrote).append(" internal clade node")
                    .append(wrote == 1 ? "" : "s").append(" (rank + NCBI id; saved with the tree).");
        }
        msg.append(lineagesKeptLine(kept));
        if (error != null) {
            msg.append("\nSome taxa could not be resolved:\n").append(error);
            resultDialog(title, msg.toString(), JOptionPane.WARNING_MESSAGE, tp, asked, source);
        } else if ((n > 0) || (wrote > 0) || (kept > 0)) {
            resultDialog(title, msg.toString(), JOptionPane.INFORMATION_MESSAGE, tp, asked, source);
        } else if (tp.cladeBandCount() > 0) {
            // every placed clade at this rank is a single-member clade and "Skip single-member clades" hid them all
            // -- distinct from "no tip could be placed" (0 bands): here the tips WERE placed, the legend was built.
            final int total = tp.cladeBandCount();
            resultDialog(title, "Placed " + total + (total == 1 ? " clade" : " clades") + " at rank \"" + rank + "\", but "
                            + (total == 1 ? "it is a single-member clade" : "they are all single-member clades")
                            + " and \"Skip single-member clades\" hid " + (total == 1 ? "it" : "them") + ".\n"
                            + "Turn that option off (or use Boxes) to show " + (total == 1 ? "it" : "them")
                            + " -- or pick a coarser rank with multi-tip clades.",
                    JOptionPane.INFORMATION_MESSAGE, tp, asked, source);
        } else {
            resultDialog(title, "Could not place any tip at rank \"" + rank + "\" from: " + source.getLabel() + ".\n"
                    + "The report lists every tip and why it stayed unplaced; try another rank or source.",
                    JOptionPane.WARNING_MESSAGE, tp, asked, source);
        }
    }

    /**
     * Counts the {@code <domain>} elements that were DROPPED while reading {@code phys} because they could not be
     * turned into a protein domain (a zero-or-negative length, a missing or unparseable coordinate). Pure, so the
     * accounting can be tested without a GUI. See {@link DomainArchitecture#getIgnoredDomainCount()}.
     */
    static int countIgnoredDomains(final Phylogeny[] phys) {
        int n = 0;
        if (phys == null) {
            return 0;
        }
        for (final Phylogeny p : phys) {
            if ((p == null) || p.isEmpty()) {
                continue; // iteratorPreorder() THROWS on an empty tree, and a file can legitimately contain one
            }
            for (final PhylogenyNodeIterator it = p.iteratorPreorder(); it.hasNext();) {
                final PhylogenyNode node = it.next();
                if (node.getNodeData().isHasSequence()
                        && (node.getNodeData().getSequence().getDomainArchitecture() != null)) {
                    n += node.getNodeData().getSequence().getDomainArchitecture().getIgnoredDomainCount();
                }
            }
        }
        return n;
    }

    /**
     * Load-time REPORT: a malformed protein domain no longer aborts the load (it is skipped -- see
     * {@link org.forester.io.parsers.phyloxml.data.DomainArchitectureParser}), but silently losing an annotation
     * would leave the user unable to tell whether the file or the program was at fault, so say it once, after the
     * trees are on screen. Informational only -- there is nothing to decide.
     */
    void reportIgnoredDomains(final Phylogeny[] phys) {
        if (isRenderingOnly()) {
            return;
        }
        final int n = countIgnoredDomains(phys);
        if (n < 1) {
            return;
        }
        JOptionPane.showMessageDialog(this,
                n + " protein domain" + ((n == 1) ? " was" : "s were") + " ignored while reading this file.\n"
                        + "A domain needs a positive length (its \"to\" must be greater than its \"from\")\n"
                        + "and both coordinates present; the rest of the tree was read normally.",
                "Malformed Protein Domains Ignored", JOptionPane.WARNING_MESSAGE);
    }

    /**
     * When true, the load-time OFFERS and REPORTS are suppressed. A command-line render builds a real (never
     * shown) frame and so goes through the same load path as the GUI -- and a modal dialog there would hang a
     * pipeline forever with nobody to answer it. Process-wide, set once by {@link FigureRenderer}.
     */
    private static boolean _rendering_only = false;

    static void setRenderingOnly( final boolean b ) {
        _rendering_only = b;
    }

    static boolean isRenderingOnly() {
        return _rendering_only;
    }

    /**
     * Just after a tree is loaded, if most of its labels are UniProt FASTA headers, offer once to extract
     * their data (the proactive half of the feature; the Tools menu item is the on-demand half). A no-op
     * for ordinary trees, so it never nags.
     */
    void offerLabelExtraction(final Phylogeny[] phys) {
        if (isRenderingOnly() || (phys == null)) {
            return;
        }
        boolean offer = false;
        for (final Phylogeny p : phys) {
            if (LabelDataExtractor.mostLabelsParsable(p)) {
                offer = true;
                break;
            }
        }
        if (!offer) {
            return;
        }
        final int choice = JOptionPane.showConfirmDialog(this,
                "These node labels look like UniProt or GenBank FASTA headers.\n"
                        + "Extract their accession, description, gene and taxonomy into proper fields?\n"
                        + "(Node names are shortened to the accession; only empty fields are filled.)",
                "Extract Data from Labels?", JOptionPane.YES_NO_OPTION, JOptionPane.QUESTION_MESSAGE);
        if (choice == JOptionPane.YES_OPTION) {
            extractLabelData();
        }
    }

    /**
     * Load-time OFFER (mirrors {@link #offerLabelExtraction}): when the CURRENT tree's tip labels look like they carry
     * sampling dates and it has no structured {@code <date>} yet, ask whether to extract them. Yes opens the preview
     * dialog ({@link #extractTipDates}). Runs before the ultrametric time-tree offer, so accepting it (which dates the
     * tree) preempts a redundant "treat as time tree" prompt.
     */
    void offerTipDateExtraction() {
        if (isRenderingOnly()) {
            return; // a modal dialog would hang a command-line render
        }
        if ((_mainpanel == null) || (_mainpanel.getCurrentTreePanel() == null)) {
            return;
        }
        if (!TipDateExtractor.shouldOffer(_mainpanel.getCurrentTreePanel().getPhylogeny())) {
            return;
        }
        final int choice = JOptionPane.showConfirmDialog(this,
                "The tip labels look like they contain sampling dates (e.g. \"…/2021-03-15\").\n"
                        + "Extract them into node dates? You'll see a preview first, and it's undoable.",
                "Extract Dates from Labels?", JOptionPane.YES_NO_OPTION, JOptionPane.QUESTION_MESSAGE);
        if (choice == JOptionPane.YES_OPTION) {
            extractTipDates();
        }
    }

    /** After a load, OFFER to label any merely-ultrametric (undated) loaded tree a time tree. A DATED tree is
     *  auto-labeled by the badge itself and needs no dialog; this handles only the ambiguous case (ultrametric
     *  could also be a UPGMA distance tree, so we ask rather than assert). One dialog covers all loaded tabs. */
    void offerTreatAsTimeTree() {
        if (isRenderingOnly()) {
            return; // a modal dialog would hang a command-line render
        }
        if (_mainpanel == null) {
            return;
        }
        final java.util.List<TreePanel> panels = _mainpanel.getTreePanels();
        if ((panels == null) || panels.isEmpty()) {
            return;
        }
        final java.util.List<TreePanel> ultrametric = new java.util.ArrayList<>();
        for (final TreePanel tp : panels) {
            if ((tp != null)
                    && (AptxUtil.detectTimeTree(tp.getPhylogeny()) == AptxUtil.TIME_TREE_KIND.ULTRAMETRIC)) {
                ultrametric.add(tp);
            }
        }
        if (ultrametric.isEmpty()) {
            return;
        }
        final String what = (ultrametric.size() == 1) ? "This tree is"
                : (ultrametric.size() + " of the loaded trees are");
        final int choice = JOptionPane.showConfirmDialog(this,
                what + " ultrametric (all tips the same distance from the root), which is typical of a\n"
                        + "dated / time tree. Label and treat "
                        + ((ultrametric.size() == 1) ? "it" : "them") + " as " + ((ultrametric.size() == 1) ? "a" : "")
                        + " time " + ((ultrametric.size() == 1) ? "tree" : "trees") + "?\n\n"
                        + "(If the branch lengths are genetic distance rather than time, choose No.)",
                "Tree Looks Like a Time Tree", JOptionPane.YES_NO_OPTION, JOptionPane.QUESTION_MESSAGE);
        if (choice == JOptionPane.YES_OPTION) {
            for (final TreePanel tp : ultrametric) {
                tp.setConfirmedTimeTree(true);
            }
        }
    }

    /**
     * The Tools "Extract Data from Labels…" operation: parse UniProt FASTA-header node names into proper
     * sequence + taxonomy fields (offline, only filling empties), shorten the names to their accession,
     * then reveal "Seq Name" + "Taxonomy Scientific" so the cleaned-up labels are visible.
     */
    void extractLabelData() {
        if (_mainpanel.getCurrentTreePanel() == null) {
            return;
        }
        final TreePanel tp = _mainpanel.getCurrentTreePanel();
        final Phylogeny phy = tp.getPhylogeny();
        if ((phy == null) || phy.isEmpty()) {
            return;
        }
        final int n = extractLabelDataAndRefit(tp);
        if (n > 0) {
            JOptionPane.showMessageDialog(this,
                    "Extracted accession, description and taxonomy from " + n + " label" + ((n == 1) ? "" : "s")
                            + ".\nNode names were shortened to their accession; \"Seq Name\" and "
                            + "\"Taxonomy Scientific\" are now shown.",
                    "Extract Data from Labels", JOptionPane.INFORMATION_MESSAGE);
        } else {
            JOptionPane.showMessageDialog(this,
                    "No UniProt or GenBank FASTA-header labels (e.g. \"tr|ACC|ENTRY … OS=… OX=…\" or "
                            + "\"NP_000537.1 … [Homo sapiens]\") were found to extract from.",
                    "Extract Data from Labels", JOptionPane.INFORMATION_MESSAGE);
        }
    }

    /**
     * The dialog-free core of {@link #extractLabelData()} (so it is unit-testable): parses the panel's tree
     * labels, and -- if anything was extracted -- reveals the freshly-populated "Seq Name" + "Taxonomy
     * Scientific" columns and re-fits the tree width. Returns the number of labels changed.
     * <p>
     * The re-fit ({@link ControlPanel#fitWidth()}) is the point: shortening the names and revealing those two
     * columns changes the horizontal extent (and, on domain-bearing trees, shifts the lined-up domain
     * architectures rightward). {@code fitWidth()} recalcs the longest-ext-node info AND resets the preferred
     * size -- which the plain {@link ControlPanel#displayedPhylogenyMightHaveChanged(boolean)} path does not,
     * leaving the panel width stale so the rightmost domain lands at/just past the panel edge and is clipped
     * until the user manually zooms.
     */
    int extractLabelDataAndRefit(final TreePanel tp) {
        final Phylogeny phy = tp.getPhylogeny();
        final Phylogeny before = phy.copy(); // the undo step, kept only when the extraction changes something
        final boolean was_edited = tp.isEdited();
        final int n = LabelDataExtractor.extract(phy);
        if (n > 0) {
            tp.pushUndoSnapshot(before, was_edited, "Extract Data from Labels");
            final String prov = LabelDataExtractor.provenanceSentence(n, phy.getNumberOfExternalNodes(), phy.getName());
            final String existing = phy.getDescription();
            phy.setDescription(ForesterUtil.isEmpty(existing) ? prov : existing + " " + prov);
            tp.setEdited(true);
            tp.getControlPanel().setCheckbox(DisplayOption.SHOW_SEQ_NAMES, true);
            tp.getControlPanel().setCheckbox(DisplayOption.SHOW_TAXONOMY_SCIENTIFIC_NAMES, true);
            // the extraction populated new fields (seq name/accession/gene name, taxonomy) on the SAME tree, so force
            // a data-presence refresh: this reveals the newly-populated Display-Data checkboxes AND (via the shared
            // choke point) rebuilds the search field selectors so the new fields are searchable -- on the manual Tools
            // path too, not only the load auto-offer path.
            tp.getControlPanel().updateDataCheckboxVisibility(true);
            tp.getControlPanel().fitWidth();
        }
        return n;
    }

    /**
     * The Tools "Extract Dates from Labels…" operation: parse a sampling date out of each tip label (ISO / numeric /
     * month-name / decimal-year / bare-year) via a PREVIEW dialog, then -- on Apply -- write it into each tip's
     * {@code <date>} + a numeric {@code data:date} property, so a tip-dated Newick/phyloXML/Nexus tree lights up the
     * Calendar axis and Color-by-date. A no-op if no label carries a recognisable date.
     */
    void extractTipDates() {
        if (_mainpanel.getCurrentTreePanel() == null) {
            return;
        }
        final TreePanel tp = _mainpanel.getCurrentTreePanel();
        final Phylogeny phy = tp.getPhylogeny();
        if ((phy == null) || phy.isEmpty()) {
            return;
        }
        boolean any = false;
        for (final TipDate t : TipDateExtractor.preview(phy, DayMonthOrder.DAY_FIRST)) {
            if (t.match() != null) {
                any = true;
                break;
            }
        }
        if (!any) {
            JOptionPane.showMessageDialog(this,
                    "No sampling dates were recognised in the tip labels.\nTried ISO (2021-03-15), numeric "
                            + "(15/03/2021), month-name (01-Dec-2015), decimal-year (2021.37) and bare-year (…/2012) "
                            + "formats.",
                    "Extract Dates from Labels", JOptionPane.INFORMATION_MESSAGE);
            return;
        }
        final TipDateExtractionDialog dlg = new TipDateExtractionDialog(this, phy);
        dlg.setVisible(true); // modal
        if (dlg.isApplied()) {
            final int n = applyTipDatesAndRefit(tp, dlg.getOrder(), dlg.isSkipExisting());
            if (n > 0) {
                // the axis follows the TREE, not the tips (Christian, 2026-10-24): a time tree (its ancestors dated)
                // keeps whatever axis it has -- derived, or chosen per tab, so no claim about it here; a tree whose
                // tips alone are dated says nothing about what its branch lengths are
                final String axis = AptxUtil.isTimeTree(phy)
                        ? "The tree is a time tree (its ancestors are dated), its time axis is as before, and "
                        : "The tree stays on its distance scale (tip dates alone do not say its branch lengths are "
                                + "years; Settings > Overlays > Time Axis > Calendar if they are), and ";
                JOptionPane.showMessageDialog(this,
                        "Wrote sampling dates to " + n + " tip" + ((n == 1) ? "" : "s") + ".\n" + axis
                                + "\"Color by\" → data:date shows the date gradient.",
                        "Extract Dates from Labels", JOptionPane.INFORMATION_MESSAGE);
            } else {
                JOptionPane.showMessageDialog(this,
                        "No new dates were written — every tip with a recognised date already has one.\n"
                                + "Uncheck \"Skip tips that already have a date\" to overwrite them.",
                        "Extract Dates from Labels", JOptionPane.INFORMATION_MESSAGE);
            }
        }
    }

    /**
     * The dialog-free core of {@link #extractTipDates()} (so it is unit-testable): writes the parsed date onto each
     * matched tip (skipping already-dated tips when requested), appends a provenance sentence, re-asks every cache
     * that reads dates (the time axis and badge, the Time | Div offer, the clock plot) and re-fits so the
     * {@code data:date} Color-by option appears. The time axis follows the TREE, not the tips: a time tree keeps its
     * axis, a divergence tree gets none from tip dates. Undoable (a checkpoint is pushed before mutating). Returns
     * the number of tips dated.
     */
    int applyTipDatesAndRefit(final TreePanel tp, final DayMonthOrder order, final boolean skip_existing) {
        final Phylogeny phy = tp.getPhylogeny();
        if ((phy == null) || phy.isEmpty()) {
            return 0;
        }
        final java.util.List<TipDate> rows = TipDateExtractor.preview(phy, order);
        int to_write = 0;
        for (final TipDate t : rows) {
            if ((t.match() != null) && !(skip_existing && t.alreadyDated())) {
                to_write++;
            }
        }
        if (to_write == 0) {
            return 0;
        }
        tp.pushUndoCheckpoint("Extract dates from labels"); // reversible: a tree-data mutation
        int written = 0;
        for (final TipDate t : rows) {
            if ((t.match() != null) && !(skip_existing && t.alreadyDated())
                    && TipDateExtractor.applyToNode(t.node(), t.match())) {
                written++;
            }
        }
        final Summary sum = TipDateExtractor.summarize(rows);
        final String prov = TipDateExtractor.provenanceSentence(written, rows.size(), sum.dominantFormat());
        final String existing = phy.getDescription();
        phy.setDescription(ForesterUtil.isEmpty(existing) ? prov : existing + " " + prov);
        tp.setEdited(true);
        phy.externalNodesHaveChanged();
        tp.invalidateTimeAxisDerivation(); // dates were added in place on the same tree -> re-derive the axis + badge
        tp.invalidateBranchLengthToggle(); // and ask the Time | Div offer + the clock plot again (a date on every node now?)
        // reveal the data:date Color-by option; the axis re-derives (Calendar only on a time tree -- tip dates alone
        // derive none); re-fit
        // (null-guarded: a minimal/embedded TreePanel may have no control panel -- the tree is still validly dated)
        if (tp.getControlPanel() != null) {
            tp.getControlPanel().updateDataCheckboxVisibility(true);
            tp.getControlPanel().populateColorByPropertyBox();
            tp.getControlPanel().showWhole();
        }
        return written;
    }


    void customizeCheckBoxMenuItem(final JCheckBoxMenuItem item, final boolean is_selected) {
        if (item != null) {
            item.setSelected(is_selected);
            item.addActionListener(this);
        }
    }

    JMenuItem customizeJMenuItem(final JMenuItem jmi) {
        if (jmi != null) {
            jmi.addActionListener(this);
        }
        return jmi;
    }

    void customizeRadioButtonMenuItem(final JRadioButtonMenuItem item, final boolean is_selected) {
        if (item != null) {
            item.setSelected(is_selected);
            item.addActionListener(this);
        }
    }

    /**
     * Opens (or brings forward) the current tab's Tree Properties window: the tree's editable name, description and
     * metadata over its statistics (View menu, Cmd-I, tab double-click, tab menu). A transient sub-tree view is
     * steered back to the whole tree first, since edits to it would be discarded on return.
     */
    void showTreeProperties() {
        final TreePanel tp = getCurrentTreePanel();
        if ((tp == null) || (tp.getPhylogeny() == null) || tp.getPhylogeny().isEmpty()) {
            return;
        }
        if (!tp.openTreePropertiesFrame() && tp.isCurrentTreeIsSubtree()) {
            JOptionPane.showMessageDialog(this,
                    "Return to the whole tree (\"Return to super-tree\") to view and edit its properties.",
                    "Sub-tree displayed", JOptionPane.INFORMATION_MESSAGE);
        }
    }

    /** Opens (or brings forward) the current tab's "Tree as Text" window on {@code format}. */
    void viewAsText(final TreeText.Format format) {
        final TreePanel tp = getCurrentTreePanel();
        if ((tp == null) || (tp.getPhylogeny() == null) || tp.getPhylogeny().isEmpty()) {
            return;
        }
        tp.openTreeTextFrame(format);
    }

    void exceptionOccuredDuringOpenFile(final Exception e) {
        try {
            _mainpanel.getCurrentTreePanel().setArrowCursor();
        } catch (final Exception ex) {
            // Do nothing.
        }
        JOptionPane.showMessageDialog(this,
                ForesterUtil.wordWrap(e.getLocalizedMessage(), 80),
                "Error during File|Open",
                JOptionPane.ERROR_MESSAGE);
    }

    void executeGSDI() {
        if (!isOKforSDI(false, true)) {
            return;
        }
        if (!_mainpanel.getCurrentPhylogeny().isRooted()) {
            JOptionPane.showMessageDialog(this,
                    "Gene tree is not rooted.",
                    "Cannot execute GSDI",
                    JOptionPane.ERROR_MESSAGE);
            return;
        }
        // GSDI re-roots a gene tree whose root has three children
        final String why = Rerooting.refusal(_mainpanel.getCurrentPhylogeny());
        if ((why != null) && (_mainpanel.getCurrentPhylogeny().getRoot().getNumberOfDescendants() == 3)) {
            JOptionPane.showMessageDialog(this,
                    "GSDI would re-root this gene tree (its root has three children).\n" + why,
                    "Cannot execute GSDI",
                    JOptionPane.ERROR_MESSAGE);
            return;
        }
        final Phylogeny gene_tree = _mainpanel.getCurrentPhylogeny().copy();
        gene_tree.setAllNodesToNotCollapse();
        gene_tree.recalculateNumberOfExternalDescendants(false);
        GSDI gsdi = null;
        final Phylogeny species_tree = getSpeciesTree().copy();
        try {
            gsdi = new GSDI(gene_tree, species_tree, false, true, true, true);
        } catch (final SDIException e) {
            JOptionPane.showMessageDialog(this,
                    e.getLocalizedMessage(),
                    "Error during GSDI",
                    JOptionPane.ERROR_MESSAGE);
            return;
        } catch (final Exception e) {
            AptxUtil.unexpectedException(e);
            return;
        }
        gene_tree.setRerootable(false);
        gene_tree.clearHashIdToNodeMap();
        gene_tree.recalculateNumberOfExternalDescendants(true);
        PhylogenyMethods.removeMadConfidences(gene_tree); // the result is a reconciliation, not a MAD rooting
        _mainpanel.addPhylogenyInNewTab(gene_tree, getConfiguration(), "gene tree", null);
        getMainPanel().getControlPanel().setShowEvents(true);
        showWhole();
        final int selected = _mainpanel.getTabbedPane().getSelectedIndex();
        _mainpanel.addPhylogenyInNewTab(species_tree, getConfiguration(), "species tree", null);
        showWhole();
        _mainpanel.getTabbedPane().setSelectedIndex(selected);
        showWhole();
        _mainpanel.getCurrentTreePanel().setEdited(true);
        final int poly = PhylogenyMethods.countNumberOfPolytomies(species_tree);
        if (gsdi.getStrippedExternalGeneTreeNodes().size() > 0) {
            JOptionPane.showMessageDialog(this,
                    "Duplications: " + gsdi.getDuplicationsSum() + "\n"
                            + "Potential duplications: "
                            + gsdi.getSpeciationOrDuplicationEventsSum() + "\n"
                            + "Speciations: " + gsdi.getSpeciationsSum() + "\n"
                            + "Stripped gene tree nodes: "
                            + gsdi.getStrippedExternalGeneTreeNodes().size() + "\n"
                            + "Taxonomy linkage based on: " + gsdi.getTaxCompBase() + "\n"
                            + "Number of polytomies in species tree used: " + poly + "\n",
                    "GSDI successfully completed",
                    JOptionPane.WARNING_MESSAGE);
        } else {
            JOptionPane.showMessageDialog(this,
                    "Duplications: " + gsdi.getDuplicationsSum() + "\n"
                            + "Potential duplications: "
                            + gsdi.getSpeciationOrDuplicationEventsSum() + "\n"
                            + "Speciations: " + gsdi.getSpeciationsSum() + "\n"
                            + "Stripped gene tree nodes: "
                            + gsdi.getStrippedExternalGeneTreeNodes().size() + "\n"
                            + "Taxonomy linkage based on: " + gsdi.getTaxCompBase() + "\n"
                            + "Number of polytomies in species tree used: " + poly + "\n",
                    "GSDI successfully completed",
                    JOptionPane.INFORMATION_MESSAGE);
        }
    }

    // GSDIR's whole job is to choose a new root, so it refuses a tree that must not be re-rooted (its menu items are
    // greyed out for such a tree; this is the backstop). True when refused.
    private boolean refuseGsdirReroot() {
        final String why = (_mainpanel.getCurrentPhylogeny() != null)
                ? Rerooting.refusal(_mainpanel.getCurrentPhylogeny()) : null;
        if (why == null) {
            return false;
        }
        JOptionPane.showMessageDialog(this, "GSDIR re-roots the gene tree.\n" + why, "Cannot execute GSDIR",
                JOptionPane.ERROR_MESSAGE);
        return true;
    }

    void executeGSDIR() {
        if (!isOKforSDI(false, false) || refuseGsdirReroot()) {
            return;
        }
        final int p = PhylogenyMethods.countNumberOfPolytomies(_mainpanel.getCurrentPhylogeny());
        if ((p > 0)
                && !((p == 1) && (_mainpanel.getCurrentPhylogeny().getRoot().getNumberOfDescendants() == 3))) {
            JOptionPane.showMessageDialog(this,
                    "Gene tree is not completely binary",
                    "Cannot execute GSDI",
                    JOptionPane.ERROR_MESSAGE);
            return;
        }
        final Phylogeny gene_tree = _mainpanel.getCurrentPhylogeny().copy();
        gene_tree.setAllNodesToNotCollapse();
        gene_tree.recalculateNumberOfExternalDescendants(false);
        GSDIR gsdir = null;
        final Phylogeny species_tree = getSpeciesTree().copy();
        try {
            gsdir = new GSDIR(gene_tree, species_tree, true, true, true);
        } catch (final SDIException e) {
            JOptionPane.showMessageDialog(this,
                    e.getLocalizedMessage(),
                    "Error during GSDIR",
                    JOptionPane.ERROR_MESSAGE);
            return;
        } catch (final Exception e) {
            AptxUtil.unexpectedException(e);
            return;
        }
        final Phylogeny result_gene_tree = gsdir.getMinDuplicationsSumGeneTree();
        result_gene_tree.setRerootable(false);
        result_gene_tree.clearHashIdToNodeMap();
        result_gene_tree.recalculateNumberOfExternalDescendants(true);
        PhylogenyMethods.removeMadConfidences(result_gene_tree); // GSDIR rerooted the tree; MAD support is stale
        PhylogenyMethods.orderAppearance(result_gene_tree.getRoot(), true, true, DESCENDANT_SORT_PRIORITY.NODE_NAME);
        _mainpanel.addPhylogenyInNewTab(result_gene_tree, getConfiguration(), "gene tree", null);
        getMainPanel().getControlPanel().setShowEvents(true);
        showWhole();
        final int selected = _mainpanel.getTabbedPane().getSelectedIndex();
        _mainpanel.addPhylogenyInNewTab(species_tree, getConfiguration(), "species tree", null);
        showWhole();
        _mainpanel.getTabbedPane().setSelectedIndex(selected);
        showWhole();
        _mainpanel.getCurrentTreePanel().setEdited(true);
        final int poly = PhylogenyMethods.countNumberOfPolytomies(species_tree);
        if (gsdir.getStrippedExternalGeneTreeNodes().size() > 0) {
            JOptionPane.showMessageDialog(this,
                    "Minimal duplications: " + gsdir.getMinDuplicationsSum() + "\n"
                            + "Speciations: " + gsdir.getSpeciationsSum() + "\n"
                            + "Stripped gene tree nodes: "
                            + gsdir.getStrippedExternalGeneTreeNodes().size() + "\n"
                            + "Taxonomy linkage based on: " + gsdir.getTaxCompBase() + "\n"
                            + "Number of polytomies in species tree used: " + poly + "\n",
                    "GSDIR successfully completed",
                    JOptionPane.WARNING_MESSAGE);
        } else {
            JOptionPane.showMessageDialog(this,
                    "Minimal duplications: " + gsdir.getMinDuplicationsSum() + "\n"
                            + "Speciations: " + gsdir.getSpeciationsSum() + "\n"
                            + "Stripped gene tree nodes: "
                            + gsdir.getStrippedExternalGeneTreeNodes().size() + "\n"
                            + "Taxonomy linkage based on: " + gsdir.getTaxCompBase() + "\n"
                            + "Number of polytomies in species tree used: " + poly + "\n",
                    "GSDIR successfully completed",
                    JOptionPane.INFORMATION_MESSAGE);
        }
    }

    /**
     * Approximate gene-tree/species-tree reconciliation (GSDIR) using a species tree BUILT FROM THE NCBI TAXONOMY of
     * the gene tree's tips, instead of a curated species tree -- the zero-setup "easy mode": the user loads only the
     * gene tree. The tips' lineages are resolved (cache first; the misses fetched online with a prompt), merged into
     * an induced taxonomy species tree, and fed to the existing {@link #executeGSDIR()}. Approximate by construction
     * (NCBI taxonomy is a classification, not a phylogeny) -- caveated up front.
     */
    void executeGSDIRwithTaxonomySpeciesTree() {
        if (refuseGsdirReroot()) {
            return;
        }
        final Phylogeny gene_tree = _mainpanel.getCurrentPhylogeny();
        if ((gene_tree == null) || gene_tree.isEmpty()) {
            return;
        }
        // GSDIR reroots the gene tree, so it must be binary (same guard executeGSDIR applies)
        final int p = PhylogenyMethods.countNumberOfPolytomies(gene_tree);
        if ((p > 0) && !((p == 1) && (gene_tree.getRoot().getNumberOfDescendants() == 3))) {
            JOptionPane.showMessageDialog(this,
                    "Gene tree is not completely binary",
                    "Cannot reconcile",
                    JOptionPane.ERROR_MESSAGE);
            return;
        }
        final int caveat = JOptionPane.showConfirmDialog(this,
                "The species tree will be derived from the NCBI taxonomy of the gene tree's tips\n"
                        + "(a classification, not a phylogeny), so the reconciliation is APPROXIMATE:\n"
                        + "  • unresolved taxonomy appears as polytomies, which keep duplication calls conservative;\n"
                        + "  • mis-classified or non-monophyletic taxa can cause errors.\n\n"
                        + "For a definitive result, use a curated species tree (Load Species Tree… then GSDIR).\n\n"
                        + "Continue with the NCBI-taxonomy species tree?",
                "Reconcile using NCBI Taxonomy",
                JOptionPane.OK_CANCEL_OPTION,
                JOptionPane.WARNING_MESSAGE);
        if (caveat != JOptionPane.OK_OPTION) {
            return;
        }
        final TaxonomicLineageService service = TreePanelUtil.getDefaultLineageService();
        final SortedSet<String> unresolved = TreePanelUtil.tipsWithoutLineage(gene_tree, service);
        if (!unresolved.isEmpty()) {
            final int choice = JOptionPane.showConfirmDialog(this,
                    unresolved.size() + " tip " + ((unresolved.size() == 1) ? "taxon has" : "taxa have")
                            + " no lineage in the tree itself.\n"
                            + "Resolve their lineages online via the NCBI and UniProt databases to build the"
                            + " species tree?\n"
                            + "Decline to build only from the lineages the tree already carries."
                            + " (Requires an internet connection.)",
                    "Resolve Taxa Online?", JOptionPane.YES_NO_OPTION, JOptionPane.QUESTION_MESSAGE);
            if (choice == JOptionPane.YES_OPTION) {
                new Thread(new OnlineTaxonResolver(this, "taxonomy species tree", unresolved,
                        err -> buildTaxonomySpeciesTreeAndReconcile(service, err))).start();
                return; // the background resolver builds + reconciles + reports when done
            }
        }
        buildTaxonomySpeciesTreeAndReconcile(service, null);
    }

    /** EDT-only: build the induced taxonomy species tree from the gene tips' (now-resolved) lineages, install it and
     *  run the existing GSDIR. {@code fetch_error} is non-null if an online resolve partially failed. */
    private void buildTaxonomySpeciesTreeAndReconcile(final TaxonomicLineageService service, final String fetch_error) {
        if (getCurrentTreePanel() != null) {
            getCurrentTreePanel().workOnWholeTree(); // (this can run long after the menu entry: an online lookup)
        }
        final Phylogeny gene_tree = _mainpanel.getCurrentPhylogeny();
        if ((gene_tree == null) || gene_tree.isEmpty()) {
            return;
        }
        final Map<PhylogenyNode, TaxonLineage> tip_lineages = TreePanelUtil.tipLineages(gene_tree, service);
        final TaxonomySpeciesTreeBuilder.Result r = TaxonomySpeciesTreeBuilder.build(tip_lineages);
        final Phylogeny species_tree = r.getSpeciesTree();
        if (species_tree.isEmpty() || (r.getSpeciesCount() < 2)) {
            JOptionPane.showMessageDialog(this,
                    "Could not build a species tree: fewer than two gene-tree tips resolved to a taxonomy."
                            + ((fetch_error != null) ? ("\n\nSome taxa could not be resolved online:\n" + fetch_error)
                                    : ""),
                    "Cannot reconcile",
                    JOptionPane.ERROR_MESSAGE);
            return;
        }
        species_tree.setName("species tree (from NCBI taxonomy)");
        species_tree.setDescription("Species tree derived from NCBI taxonomy (a classification, not a phylogeny); "
                + "reconciliation is approximate.");
        setSpeciesTree(species_tree);
        executeGSDIR(); // reuses the whole reconcile + open-tabs + report path (its report shows the polytomy count)
        if (fetch_error != null) {
            JOptionPane.showMessageDialog(this,
                    "Some taxa could not be resolved online (they were left out of the species tree):\n" + fetch_error,
                    "Online resolution incomplete",
                    JOptionPane.WARNING_MESSAGE);
        }
    }

    void executeLineageInference() {
        if ((_mainpanel.getCurrentPhylogeny() == null) || (_mainpanel.getCurrentPhylogeny().isEmpty())) {
            return;
        }
        if (!_mainpanel.getCurrentPhylogeny().isRooted()) {
            JOptionPane.showMessageDialog(this,
                    "Phylogeny is not rooted.",
                    "Cannot infer ancestral taxonomies",
                    JOptionPane.ERROR_MESSAGE);
            return;
        }
        final JCheckBox overwrite_cb = new JCheckBox("Overwrite existing internal-node taxonomies", false);
        final Object[] message = {
                "Assign each internal node the deepest taxon shared by all of its descendant tips.",
                "By default, internal nodes that already carry a taxonomy are kept.",
                overwrite_cb };
        final int opt = JOptionPane.showConfirmDialog(this, message, "Infer Ancestor Taxonomies",
                JOptionPane.OK_CANCEL_OPTION, JOptionPane.QUESTION_MESSAGE);
        if (opt != JOptionPane.OK_OPTION) {
            return;
        }
        final boolean overwrite = overwrite_cb.isSelected();
        final TreePanel tp = _mainpanel.getCurrentTreePanel();
        // Work on a copy: the pure engine mutates internal-node taxa, and the undo checkpoint (taken in
        // AncestralTaxonomyInferrer.commit) snapshots the still-untouched LIVE tree before the copy is installed.
        final Phylogeny phy = _mainpanel.getCurrentPhylogeny().copy();
        final TaxonomicLineageService service = TreePanelUtil.getDefaultLineageService();
        final SortedSet<String> unresolved = TreePanelUtil.tipsWithoutLineage(phy, service);
        if (!unresolved.isEmpty()) {
            final int choice = JOptionPane.showConfirmDialog(this,
                    unresolved.size() + " tip " + ((unresolved.size() == 1) ? "taxon has" : "taxa have")
                            + " no lineage in the tree itself.\n"
                            + "Resolve their lineages online via the NCBI and UniProt databases so their ancestors"
                            + " can be inferred?\n"
                            + "Decline to infer only from the lineages the tree already carries."
                            + " (Requires an internet connection.)",
                    "Resolve Taxa Online?", JOptionPane.YES_NO_OPTION, JOptionPane.QUESTION_MESSAGE);
            if (choice == JOptionPane.YES_OPTION) {
                new Thread(new OnlineTaxonResolver(this, "ancestral taxonomy", unresolved,
                        err -> runAncestralInference(tp, phy, service, overwrite, err))).start();
                return; // the background resolver infers and reports when done
            }
        }
        runAncestralInference(tp, phy, service, overwrite, null);
    }

    static final String CHECK_INTERNAL_TAXA = "Check Internal Taxa against Tips & NCBI…";

    /**
     * Analysis > "Check Internal Taxa against Tips & NCBI…": audits every internal node's taxonomy against the
     * lineages of the tips below it and against NCBI Taxonomy (see {@link InternalTaxonomyAudit}), after an optional
     * online lookup of what neither the tree nor the cache holds, and opens the findings as a report whose "Apply
     * corrections" button writes the proposals (undoable, with provenance).
     */
    void checkInternalTaxa() {
        final TreePanel tp = _mainpanel.getCurrentTreePanel();
        if ((tp == null) || (tp.getPhylogeny() == null) || tp.getPhylogeny().isEmpty()) {
            return;
        }
        final Phylogeny phy = tp.getPhylogeny();
        final TaxonomicLineageService service = TreePanelUtil.getDefaultLineageService();
        final SortedSet<String> lookups = new java.util.TreeSet<>(TreePanelUtil.tipsWithoutLineage(phy, service));
        final int tips_missing = lookups.size();
        final java.util.Set<String> internal_missing = InternalTaxonomyAudit.internalTaxaToLookUp(phy, service);
        lookups.addAll(internal_missing);
        final JCheckBox online_cb = new JCheckBox("Look up online what neither the tree nor the cache holds ("
                + tips_missing + (tips_missing == 1 ? " tip" : " tips") + ", " + internal_missing.size()
                + " internal " + (internal_missing.size() == 1 ? "taxon" : "taxa") + "; needs an internet connection)",
                !lookups.isEmpty());
        online_cb.setEnabled(!lookups.isEmpty());
        final Object[] message = {
                "Check every internal node's taxonomy against the lineages of the tips below it",
                "(a taxon none of them belongs to is a wrong taxon; one only some belong to sits too deep;",
                "the tips also tell its rank) and against NCBI Taxonomy by its id (name and rank).",
                "The findings open as a report; its \"Apply corrections\" button writes the proposals (undoable).",
                " ", online_cb };
        if (JOptionPane.showConfirmDialog(this, message, "Check Internal Taxa", JOptionPane.OK_CANCEL_OPTION,
                JOptionPane.QUESTION_MESSAGE) != JOptionPane.OK_OPTION) {
            return;
        }
        if (online_cb.isSelected() && !lookups.isEmpty()) {
            new Thread(new OnlineTaxonResolver(this, "internal-taxa check", lookups,
                    err -> runInternalTaxaCheck(tp, service, err))).start();
            return;
        }
        runInternalTaxaCheck(tp, service, null);
    }

    /**
     * EDT-only: audits the LIVE tree (cache-only), opens the report window and returns it; {@code fetch_error} is
     * non-null when an online lookup partially failed. The window's action applies the corrections through
     * {@link TreePanel#applyInternalTaxonomyCorrections}.
     */
    ReportWindow runInternalTaxaCheck(final TreePanel tp, final TaxonomicLineageService service,
                                      final String fetch_error) {
        tp.workOnWholeTree(); // (this can run long after the menu entry: an online lookup) every tip is audited
        final Phylogeny phy = tp.getPhylogeny();
        final java.util.List<InternalTaxonomyAudit.Finding> findings = InternalTaxonomyAudit
                .audit(phy, TreePanelUtil.tipLineages(phy, service), service);
        final InternalTaxonomyAuditReport report = new InternalTaxonomyAuditReport(findings);
        final String title = "Check Internal Taxa: report";
        if (fetch_error != null) {
            JOptionPane.showMessageDialog(this, "Some taxa could not be resolved:\n" + fetch_error, title,
                    JOptionPane.WARNING_MESSAGE);
        }
        final int proposals = report.proposalCount();
        final ReportWindow w = new ReportWindow(this, title, report,
                getCurrentDir(DirectoryPreferences.Category.EXPORT),
                dir -> setCurrentDir(DirectoryPreferences.Category.EXPORT, dir),
                (proposals > 0) ? ("Apply " + proposals + (proposals == 1 ? " correction" : " corrections")) : null,
                (proposals > 0) ? () -> {
                    final int changed = tp.applyInternalTaxonomyCorrections(findings);
                    repaint();
                    JOptionPane.showMessageDialog(this, "Corrected " + changed + " internal node taxonom"
                            + (changed == 1 ? "y" : "ies") + " (undo with Edit > Undo).", title,
                            JOptionPane.INFORMATION_MESSAGE);
                } : null);
        showViewerWindow(w);
        return w;
    }

    /** EDT-only: build the tip lineages (cache + on-tree), run the pure inference engine on {@code phy}, and (when
     *  anything was assigned) commit it undoably; then report. {@code fetch_error} is non-null if an online resolve
     *  partially failed. */
    private void runAncestralInference(final TreePanel tp,
                                       final Phylogeny phy,
                                       final TaxonomicLineageService service,
                                       final boolean overwrite,
                                       final String fetch_error) {
        final Map<PhylogenyNode, TaxonLineage> tip_lineages = TreePanelUtil.tipLineages(phy, service);
        final AncestralTaxonomyInference.InferenceResult result = AncestralTaxonomyInference
                .inferInternalTaxonomies(phy, tip_lineages, overwrite);
        if (result.getAssigned() > 0) {
            new AncestralTaxonomyInferrer(this, tp, phy, overwrite).commit(result.getAssigned());
        }
        reportAncestralInference(result, fetch_error);
    }

    private void reportAncestralInference(final AncestralTaxonomyInference.InferenceResult result,
                                          final String fetch_error) {
        String msg = AncestralTaxonomyInferrer.inferenceSummary(result.getAssigned(), result.getSkippedExisting(),
                result.getUnresolvedTips());
        if (fetch_error != null) {
            msg += "\n\nSome taxa could not be resolved online:\n" + fetch_error;
            JOptionPane.showMessageDialog(this, msg, "Ancestral Taxonomy Inference", JOptionPane.WARNING_MESSAGE);
        }
        else {
            JOptionPane.showMessageDialog(this, msg, "Ancestral Taxonomy Inference Completed",
                    JOptionPane.INFORMATION_MESSAGE);
        }
    }

    ControlPanel getControlPanel() {
        return getMainPanel().getControlPanel();
    }

    /** The directory the given dialog category should open in: the last one used for that purpose if it is still
     *  readable, otherwise the home/Desktop fallback. The fallback is NOT stored, so only user-chosen directories
     *  are ever remembered/persisted. */
    File getCurrentDir(final DirectoryPreferences.Category cat) {
        final File dir = _current_dirs.get(cat);
        if ((dir != null) && dir.canRead()) { // a persisted / just-used dir that still resolves (validated here,
            return dir;                       // lazily, not at startup -- so a stale network path can't hang launch)
        }
        if ((_startup_dir != null) && _startup_dir.canRead()) {
            return _startup_dir; // transient launch default (never persisted)
        }
        return fallbackDir();
    }

    private static File fallbackDir() {
        File dir = null;
        if (ForesterUtil.isWindows()) {
            try {
                dir = new File(WindowsUtils.getCurrentUserDesktopPath());
            } catch (final Exception e) {
                dir = null;
            }
        }
        if ((dir == null) || !dir.canRead()) {
            if (System.getProperty("user.home") != null) {
                dir = new File(System.getProperty("user.home"));
            } else if (System.getProperty("user.dir") != null) {
                dir = new File(System.getProperty("user.dir"));
            }
        }
        return dir;
    }

    TreePanel getCurrentTreePanel() {
        return getMainPanel().getCurrentTreePanel();
    }

    /** Test hook: the View-menu "Find Next" item (⌘G), so a test can doClick() its accelerator dispatch. */
    JMenuItem getFindNextHitItemForTest() {
        return _find_next_hit_item;
    }

    /** Test hook: the View-menu "Find Previous" item (⌘⇧G). */
    JMenuItem getFindPreviousHitItemForTest() {
        return _find_prev_hit_item;
    }


    final Phylogeny getSpeciesTree() {
        return _species_tree;
    }

    void initializeTypeMenu(final Options options) {
        setTypeMenuToAllUnselected();
        switch (options.getPhylogenyGraphicsType()) {
            case EURO_STYLE:
                _euro_type_cbmi.setSelected(true);
                break;
            case ROUNDED:
                _rounded_type_cbmi.setSelected(true);
                break;
            case TRIANGULAR:
                _triangular_type_cbmi.setSelected(true);
                break;
            case UNROOTED:
                _unrooted_type_cbmi.setSelected(true);
                break;
            case CIRCULAR:
                _circular_type_cbmi.setSelected(true);
                break;
            default:
                _rectangular_type_cbmi.setSelected(true);
                break;
        }
    }

    boolean isOKforSDI(final boolean species_tree_has_to_binary, final boolean gene_tree_has_to_binary) {
        if ((_mainpanel.getCurrentPhylogeny() == null) || _mainpanel.getCurrentPhylogeny().isEmpty()) {
            return false;
        } else if ((getSpeciesTree() == null) || getSpeciesTree().isEmpty()) {
            JOptionPane.showMessageDialog(this,
                    "No species tree loaded",
                    "Cannot execute GSDI",
                    JOptionPane.ERROR_MESSAGE);
            return false;
        } else if (species_tree_has_to_binary && !getSpeciesTree().isCompletelyBinary()) {
            JOptionPane.showMessageDialog(this,
                    "Species tree is not completely binary",
                    "Cannot execute GSDI",
                    JOptionPane.ERROR_MESSAGE);
            return false;
        } else if (gene_tree_has_to_binary && !_mainpanel.getCurrentPhylogeny().isCompletelyBinary()) {
            JOptionPane.showMessageDialog(this,
                    "Gene tree is not completely binary",
                    "Cannot execute GSDI",
                    JOptionPane.ERROR_MESSAGE);
            return false;
        } else {
            return true;
        }
    }

    boolean isSubtreeDisplayed() {
        if (getCurrentTreePanel() != null) {
            if (getCurrentTreePanel().isCurrentTreeIsSubtree()) {
                JOptionPane
                        .showMessageDialog(this,
                                "This operation can only be performed on a complete tree, not on the currently displayed sub-tree only.",
                                "Operation can not be exectuted on a sub-tree",
                                JOptionPane.WARNING_MESSAGE);
                return true;
            }
        }
        return false;
    }

    void midpointRoot() {
        if (_mainpanel.getCurrentTreePanel() != null) {
            _mainpanel.getCurrentTreePanel().midpointRoot();
        }
    }

    void bestClockRoot() {
        if (_mainpanel.getCurrentTreePanel() != null) {
            _mainpanel.getCurrentTreePanel().bestClockRoot();
        }
    }

    void madRoot() {
        if (_mainpanel.getCurrentTreePanel() != null) {
            _mainpanel.getCurrentTreePanel().madRoot();
        }
    }

    void resetSearch() {
        getMainPanel().getCurrentTreePanel().setFoundNodes0(null);
        getMainPanel().getCurrentTreePanel().setFoundNodes1(null);
        getMainPanel().getControlPanel().setSearchFoundCountsOnLabel0(0);
        getMainPanel().getControlPanel().getSearchFoundCountsLabel0().setVisible(false);
        getMainPanel().getControlPanel().getSearchTextField0().setText("");
        getMainPanel().getControlPanel().getSearchResetButton0().setEnabled(false);
        getMainPanel().getControlPanel().getSearchResetButton0().setVisible(false);
        getMainPanel().getControlPanel().setSearchFoundCountsOnLabel1(0);
        getMainPanel().getControlPanel().getSearchFoundCountsLabel1().setVisible(false);
        getMainPanel().getControlPanel().getSearchTextField1().setText("");
        getMainPanel().getControlPanel().getSearchResetButton1().setEnabled(false);
        getMainPanel().getControlPanel().getSearchResetButton1().setVisible(false);
    }

    void setCurrentDir(final DirectoryPreferences.Category cat, final File current_dir) {
        if (current_dir != null) {
            _current_dirs.put(cat, current_dir);
        }
    }

    void setOptions(final Options options) {
        _options = options;
    }

    /** The currently-open modeless Settings dialog (set/cleared by the launcher), or null. */
    SettingsDialog _open_settings_dialog;

    /** The open Clock plot window (it plots the current tab), or null. */
    private ClockPlotWindow _clock_plot_window;

    ClockPlotWindow clockPlotWindow() {
        return _clock_plot_window;
    }

    /** The Clock plot button: opens the window for the current tab's tree, or closes it when open. */
    void toggleClockPlot() {
        if (_clock_plot_window != null) {
            _clock_plot_window.dispose();
            return;
        }
        final TreePanel tp = (getMainPanel() == null) ? null : getMainPanel().getCurrentTreePanel();
        if (tp == null) {
            return;
        }
        final ClockPlotWindow w = new ClockPlotWindow(this);
        if (!addViewerWindow(w)) {
            return;
        }
        _clock_plot_window = w;
        if (!w.showFor(tp)) {
            _clock_plot_window = null;
            w.dispose();
        }
        syncClockPlotButton();
    }

    /** Closes NOW: the window forgets itself as it is disposed, not when a later event says so. */
    void clockPlotWindowClosed(final ClockPlotWindow w) {
        if (_clock_plot_window == w) {
            _clock_plot_window = null;
            syncClockPlotButton();
        }
    }

    private void syncClockPlotButton() {
        if ((getMainPanel() != null) && (getMainPanel().getControlPanel() != null)) {
            getMainPanel().getControlPanel().populateBranchLengthsControl();
        }
    }

    /** Track the open Settings dialog so a main-window tab switch can re-seed its per-tab controls; auto-clears when
     *  the dialog is disposed. */
    void setOpenSettingsDialog(final SettingsDialog dialog) {
        _open_settings_dialog = dialog;
    }

    /** Re-seed the open (modeless) Settings dialog's per-tab controls (tree style, palette, Time Axis) after a tab
     *  switch, so it reflects the now-current tree. No-op when the dialog isn't open. */
    void refreshOpenSettingsDialog() {
        if ((_open_settings_dialog != null) && _open_settings_dialog.isShowing()) {
            _open_settings_dialog.refreshCurrentTabControls();
        }
    }

    void setSelectedTypeInTypeMenu(final PHYLOGENY_GRAPHICS_TYPE type) {
        setTypeMenuToAllUnselected();
        switch (type) {
            case CIRCULAR:
                _circular_type_cbmi.setSelected(true);
                break;
            case EURO_STYLE:
                _euro_type_cbmi.setSelected(true);
                break;
            case ROUNDED:
                _rounded_type_cbmi.setSelected(true);
                break;
            case RECTANGULAR:
                _rectangular_type_cbmi.setSelected(true);
                break;
            case TRIANGULAR:
                _triangular_type_cbmi.setSelected(true);
                break;
            case UNROOTED:
                _unrooted_type_cbmi.setSelected(true);
                break;
            default:
                throw new IllegalArgumentException("unknown type: " + type);
        }
    }

    final void setSpeciesTree(final Phylogeny species_tree) {
        _species_tree = species_tree;
    }

    void setTypeMenuToAllUnselected() {
        _euro_type_cbmi.setSelected(false);
        _rounded_type_cbmi.setSelected(false);
        _triangular_type_cbmi.setSelected(false);
        _rectangular_type_cbmi.setSelected(false);
        _unrooted_type_cbmi.setSelected(false);
        _circular_type_cbmi.setSelected(false);
    }

    /**
     * The export/save file choosers are standalone (never part of a window's component tree), so a runtime theme
     * switch does not reach them. Refresh their UI explicitly so they always match the current FlatLaf theme.
     */
    void refreshFileChoosersLookAndFeel() {
        for (final JFileChooser fc : new JFileChooser[] { _writetopdf_filechooser, _writetographics_filechooser,
                _save_filechooser }) {
            if (fc != null) {
                SwingUtilities.updateComponentTreeUI(fc);
            }
        }
    }

    void setDarkMode(final boolean dark) {
        if (_embedded) {
            return; // the look and feel, and every window it restyles, belong to the host
        }
        final Configuration.UI ui = dark ? Configuration.UI.FLAT_DARK : Configuration.UI.FLAT_LIGHT;
        getConfiguration().setUi(ui);
        Configuration.saveUiPreference(ui);
        installLookAndFeel(ui);
        // restyle every open window with the new look-and-feel
        for (final Window window : Window.getWindows()) {
            SwingUtilities.updateComponentTreeUI(window);
        }
        // standalone file choosers are not part of any window, so refresh them too
        refreshFileChoosersLookAndFeel();
        // make the tree canvas follow the light/dark theme
        updateTreeCanvasColors(ui);
        // the control panel's sun/moon toggle always offers the OTHER theme -- flip its glyph/tooltip. Done here
        // (not in the button's own listener) so EVERY path that changes the theme keeps the button truthful.
        if ((getMainPanel() != null) && (getMainPanel().getControlPanel() != null)) {
            getMainPanel().getControlPanel().updateThemeToggle();
        }
    }

    void updateTreeCanvasColors(final Configuration.UI ui) {
        if (getMainPanel() == null) {
            return;
        }
        final TreeColorSet colorset = getMainPanel().getTreeColorSet();
        if (colorset == null) {
            return;
        }
        // keep the found-node palette ("Found/Selected Colors" setting) in sync, then set the light/dark scheme --
        // both re-derive the found colors, so they end up correct for the new scheme + choice
        if (getOptions() != null) {
            colorset.setFoundColor(getOptions().getFoundColor());
        }
        // scheme 0 = Dark, scheme 1 = Light (TreeColorSet has only these two)
        colorset.setColorSchema(ui == Configuration.UI.FLAT_DARK ? 0 : 1);
        for (final TreePanel tree_panel : getMainPanel().getTreePanels()) {
            tree_panel.setBackground(colorset.getBackgroundColor());
        }
        if (getMainPanel().getCurrentTreePanel() != null) {
            getMainPanel().getCurrentTreePanel().repaint();
        }
    }


    private static boolean isRadialType(final PHYLOGENY_GRAPHICS_TYPE t) {
        return (t == PHYLOGENY_GRAPHICS_TYPE.CIRCULAR) || (t == PHYLOGENY_GRAPHICS_TYPE.UNROOTED);
    }

    void typeChanged(final Object o) {
        updateTypeCheckboxes(getOptions(), o);
        updateOptions(getOptions());
        if (getCurrentTreePanel() != null) {
            final PHYLOGENY_GRAPHICS_TYPE previous_type = getCurrentTreePanel().getPhylogenyGraphicsType();
            final PHYLOGENY_GRAPHICS_TYPE new_type = getOptions().getPhylogenyGraphicsType();
            // Triangular draws straight chords to each clade's extreme tips, so it only reads cleanly when the tips are
            // aligned (a cladogram) or the tree is near-ultrametric -- on a ragged phylogram the chords cross the
            // branches. So on a TRANSITION to Triangular, nudge THIS tab to a CLADOGRAM (the user stays free to switch
            // back to P, e.g. for a near-clock tree). Gated on a real transition (previous_type != TRIANGULAR) so
            // re-selecting the already-current Triangular style does NOT re-clobber a deliberate P choice; only when the
            // tree has branch lengths and is currently a phylogram. The nudge does its own re-fit below, so the
            // general re-fit is skipped when it fires (that fit would be on the stale pre-cladogram layout).
            final boolean nudge_to_cladogram = (previous_type != PHYLOGENY_GRAPHICS_TYPE.TRIANGULAR)
                    && (new_type == PHYLOGENY_GRAPHICS_TYPE.TRIANGULAR) && getCurrentTreePanel().isPhyHasBranchLengths()
                    && getCurrentTreePanel().getControlPanel().isDrawPhylogram();
            // Any transition INTO or OUT OF a radial layout is re-fitted below, AFTER the panel has its new type. A
            // fit taken before the type changed (as this did until 2026-09-27) is a fit of the OLD layout: leaving
            // circular for rectangular, the label reach it computed was circular's -- where the domain track is
            // sized from the radius -- so rectangular opened with the domain column 110 px inside the names
            // (Christian: "labels and domains overlapping"; measured 137 px of reach against the 247 a fit gives).
            final boolean radial_involved = isRadialType(previous_type) || isRadialType(new_type);
            // The phylogram/cladogram (P/A/C) radios apply in EVERY layout that can honor branch lengths -- since
            // 0.11.7 the CIRCULAR layout renders a real phylogram (isCircularPhylogram) and UNROOTED always has, so the
            // radios are enabled purely on branch-length presence (the old "&& new_type != CIRCULAR" force-disable was a
            // pre-0.11.7 leftover that greyed the radios out in circular even though the paint now responds to them).
            // set the panel's new type FIRST: setDrawPhylogramEnabled decides whether "A" (aligned phylogram) is
            // live by asking the panel what layout it is in, and in UNROOTED there is nothing to align labels to
            getCurrentTreePanel().setPhylogenyGraphicsType(getOptions().getPhylogenyGraphicsType());
            // entering/leaving the unrooted layout adds/removes the root-dependent search fields for a tree declared
            // unrooted (a no-op for every other tree: the field list is unchanged)
            getCurrentTreePanel().getControlPanel().rebuildSearchFields(false);
            getCurrentTreePanel().getControlPanel().setDrawPhylogramEnabled(getCurrentTreePanel().isPhyHasBranchLengths());
            // switching TO a radial layout with domains on: auto-enable "Radial Labels" so the domains show (a
            // spoke-riding domain bar needs radial labels; horizontal labels suppress it)
            enableRadialLabelsIfDomainsInRadialLayout();
            // Apply the Triangular->Cladogram nudge computed above. setTreeDisplayType does NOT fire the P/A/C
            // actionPerformed, so the persisted global display-type default is untouched -- a per-tab nudge only.
            if (nudge_to_cladogram) {
                getCurrentTreePanel().getControlPanel().setTreeDisplayType(Options.PHYLOGENY_DISPLAY_TYPE.CLADOGRAM);
                getCurrentTreePanel().getControlPanel().showWhole();
            }
            if (radial_involved && !nudge_to_cladogram) {
                // now that the panel IS its new type -- and its P/A state and label direction are settled -- fit it:
                // a radial destination gets its SQUARE canvas fitted to the viewport (else the first radial frame draws
                // in the stale rectangular canvas, off-centre until a re-fit), and a rectangular destination gets its
                // label reach and x-distance recomputed for a column layout (else the domain track lands on the names)
                getCurrentTreePanel().getControlPanel().showWhole();
            }
            // Relabel the zoom cluster for the new layout (rectangular <-> radial): the X-/X+ zoom buttons become
            // rotate controls, Y+/Y- become a plain +/- zoom, E greys out, and W becomes the label-direction flip.
            getCurrentTreePanel().getControlPanel().updateZoomButtonsForLayout();
            updateScreenTextAntialias(getMainPanel().getTreePanels());
            // "Auto-hide Labels" stays live in EVERY layout. It used to be greyed out for unrooted, from the years
            // when that layout thinned nothing; the radial rule (a label or number is drawn only where nothing
            // already drawn is in its way) now reads the same checkbox in all five layouts, so a greyed box would
            // show the user a control that does something and tell them it does not (Christian, 2026-09-27).
            // Keep the control panel's five-way layout row lit on the right button, and re-seed an open Settings
            // dialog (its Rectangular-style dropdown greys out for the radial layouts). Done HERE rather than in
            // the buttons' own listeners so every path that changes the style -- a layout button, the Settings
            // dropdown, a tree load, Reset to Defaults -- leaves the row truthful.
            getCurrentTreePanel().getControlPanel().syncLayoutButtons();
            refreshOpenSettingsDialog();
        }
    }

    /** Flips the node-label direction (horizontal &lt;-&gt; radial) from the radial "L" zoom-cluster button. Drives
     *  the SAME "Radial Labels" checkbox path a Settings toggle uses -- flip the checkbox, then {@code updateOptions}
     *  writes {@code Options._node_label_direction} -- so the option, its menu/dialog state, GuiPreferences
     *  persistence and Reset-to-Defaults all stay consistent (setSelected does not fire the item's action, hence the
     *  explicit updateOptions). Then repaints the current tree. */
    /** When domain architectures are shown in a radial (circular/unrooted) layout, node labels must ride the spoke
     *  for the domain bars to sit cleanly past them (a horizontal label + a spoke-riding bar clash, and the bars are
     *  suppressed under horizontal labels). So the moment domains + a radial layout coincide -- on load, when the user
     *  turns domains on, or when the user switches to a radial layout -- auto-enable "Radial Labels" so the domains are
     *  immediately visible. Sets the option AND syncs the menu checkbox (kept consistent for updateOptions / Reset /
     *  GuiPreferences). No-op if already radial-labelled, not a radial layout, or domains are off. */
    void enableRadialLabelsIfDomainsInRadialLayout() {
        final TreePanel tp = getCurrentTreePanel();
        if (tp == null) {
            return;
        }
        if (tp.isRadialLayout() && (tp.getControlPanel() != null) && tp.getControlPanel().isShowDomainArchitectures()
                && (getOptions().getNodeLabelDirection() != NODE_LABEL_DIRECTION.RADIAL)) {
            setNodeLabelDirection(NODE_LABEL_DIRECTION.RADIAL);
            tp.repaint();
        }
    }

    /** Sets the radial layouts' label direction the way the menu does: the option AND its checkbox together.
     *  {@link #updateOptions} rewrites the option from the checkbox on every menu action, so an option set on its
     *  own (as a figure's {@code labeldirection} once was) is undone by the next click anywhere in the menus, while
     *  the checkbox goes on showing the direction the user did not get (a review find, 2026-09-27). */
    void setNodeLabelDirection(final NODE_LABEL_DIRECTION direction) {
        getOptions().setNodeLabelDirection(direction);
        if (_label_direction_cbmi != null) {
            _label_direction_cbmi.setSelected(direction == NODE_LABEL_DIRECTION.RADIAL);
        }
    }

    void toggleRadialLabelDirection() {
        if (_label_direction_cbmi != null) {
            _label_direction_cbmi.setSelected(!_label_direction_cbmi.isSelected());
            updateOptions(getOptions());
            if (getCurrentTreePanel() != null) {
                getCurrentTreePanel().repaint();
            }
        }
    }

    void updateOptions(final Options options) {
        options.setAbbreviateScientificTaxonNames((_abbreviate_scientific_names != null)
                && _abbreviate_scientific_names.isSelected());
        options.setUseItalicScientificNames((_use_italic_scientific_names_cbmi != null)
                && _use_italic_scientific_names_cbmi.isSelected());
        options.setOutlineFontsInVectorExport((_outline_fonts_in_vector_export_cbmi != null)
                && _outline_fonts_in_vector_export_cbmi.isSelected());
        options.setTransparentExportBackground((_transparent_export_background_cbmi != null)
                && _transparent_export_background_cbmi.isSelected());
        // guarded (not the `!= null && isSelected` pattern): defaults ON, so a null checkbox must keep the
        // default/persisted value rather than clear it (cf. show_tree_name)
        if (_graphics_export_white_background_cbmi != null) {
            options.setGraphicsExportWhiteBackground(_graphics_export_white_background_cbmi.isSelected());
        }
        options.setColorLabelsSameAsParentBranch((_color_labels_same_as_parent_branch != null)
                && _color_labels_same_as_parent_branch.isSelected());
        options.setShowDefaultNodeShapesInternal((_show_default_node_shapes_internal_cbmi != null)
                && _show_default_node_shapes_internal_cbmi.isSelected());
        if ((_internal_labels_above_branch_rbmi != null) && (_internal_labels_right_of_node_rbmi != null)) {
            options.setInternalLabelsAboveBranch(_internal_labels_above_branch_rbmi.isSelected());
        }
        options.setShowDefaultNodeShapesExternal((_show_default_node_shapes_external_cbmi != null)
                && _show_default_node_shapes_external_cbmi.isSelected());
        options.setShowDefaultNodeShapesForMarkedNodes((_show_default_node_shapes_for_marked_cbmi != null)
                && _show_default_node_shapes_for_marked_cbmi.isSelected());
        if ((_non_lined_up_cladograms_rbmi != null) && (_non_lined_up_cladograms_rbmi.isSelected())) {
            options.setCladogramType(CLADOGRAM_TYPE.NON_LINED_UP);
        } else if ((_ext_node_dependent_cladogram_rbmi != null) && (_ext_node_dependent_cladogram_rbmi.isSelected())) {
            options.setCladogramType(CLADOGRAM_TYPE.LINED_UP);
        }
        // The search options (case/words/regex/inverse/properties) are now set directly on Options
        // by the control-panel checkboxes, so they are intentionally not read from menu items here.
        options.setShowScaleGrid((_show_scale_grid_cbmi != null) && _show_scale_grid_cbmi.isSelected());
        options.setShowScaleAxis((_show_scale_axis_cbmi != null) && _show_scale_axis_cbmi.isSelected());
        options.setShowHpdBars((_show_hpd_bars_cbmi != null) && _show_hpd_bars_cbmi.isSelected());
        options.setShowFossilRangeBars((_show_fossil_range_bars_cbmi != null) && _show_fossil_range_bars_cbmi.isSelected());
        options.setShowZebraStripes((_show_zebra_stripes_cbmi != null) && _show_zebra_stripes_cbmi.isSelected());
        options.setBreakLongBranches((_break_long_branches_cbmi != null) && _break_long_branches_cbmi.isSelected());
        options.setShowInternalTaxonomyKey(
                (_show_internal_taxonomy_key_cbmi != null) && _show_internal_taxonomy_key_cbmi.isSelected());
        options.setTipLabelsBelowColumns((_tip_labels_below_columns_cbmi != null)
                && _tip_labels_below_columns_cbmi.isSelected());
        options.setReserveLegendColumn((_legend_column_cbmi != null) && _legend_column_cbmi.isSelected());
        options.setReverseTipOrder((_reverse_tip_order_cbmi != null) && _reverse_tip_order_cbmi.isSelected());
        options.setBoldFoundLabels((_bold_found_labels_cbmi != null) && _bold_found_labels_cbmi.isSelected());
        options.setDimNonMatches((_dim_non_matches_cbmi != null) && _dim_non_matches_cbmi.isSelected());
        options.setPulseFoundNodes((_pulse_found_nodes_cbmi != null) && _pulse_found_nodes_cbmi.isSelected());
        if (_check_for_updates_cbmi != null) {
            options.setCheckForUpdatesAtLaunch(_check_for_updates_cbmi.isSelected());
        }
        if ((_show_scale_cbmi != null) && _show_scale_cbmi.isEnabled()) {
            options.setShowScale(_show_scale_cbmi.isSelected());
        }
        if (_show_tree_name_cbmi != null) {
            options.setShowTreeName(_show_tree_name_cbmi.isSelected());
        }
        if (_label_direction_cbmi != null) {
            if (_label_direction_cbmi.isSelected()) {
                options.setNodeLabelDirection(NODE_LABEL_DIRECTION.RADIAL);
            } else {
                options.setNodeLabelDirection(NODE_LABEL_DIRECTION.HORIZONTAL);
            }
        }
        options.setShowOverview((_show_overview_cbmi != null) && _show_overview_cbmi.isSelected());
        options.setShowConfidenceStddev((_show_confidence_stddev_cbmi != null)
                && _show_confidence_stddev_cbmi.isSelected());
        options.setShowMadConfidence((_show_mad_confidence_cbmi != null) && _show_mad_confidence_cbmi.isSelected());
        options.setAntialiasExport((_antialias_export_cbmi != null) && _antialias_export_cbmi.isSelected());
        if ((_use_brackets_for_conf_in_nh_export_cbmi != null)
                && _use_brackets_for_conf_in_nh_export_cbmi.isSelected()) {
            options.setNhConversionSupportValueStyle(NH_CONVERSION_SUPPORT_VALUE_STYLE.IN_SQUARE_BRACKETS);
        } else if ((_use_internal_names_for_conf_in_nh_export_cbmi != null)
                && _use_internal_names_for_conf_in_nh_export_cbmi.isSelected()) {
            options.setNhConversionSupportValueStyle(NH_CONVERSION_SUPPORT_VALUE_STYLE.AS_INTERNAL_NODE_NAMES);
        } else {
            options.setNhConversionSupportValueStyle(NH_CONVERSION_SUPPORT_VALUE_STYLE.NONE);
        }
        options.setExportBlackAndWhite((_export_black_and_white_cbmi != null)
                && _export_black_and_white_cbmi.isSelected());
        // Taxonomy extraction from node names has no GUI control any more; Options keeps its default
        // (TAXONOMY_EXTRACTION.NO) so the NHX/Nexus parsers read with no extraction.
        options.setReplaceUnderscoresInNhParsing((_replace_underscores_cbmi != null)
                && _replace_underscores_cbmi.isSelected());
        options.setAllowErrorsInDistanceToParent((_allow_errors_in_distance_to_parent_cbmi != null)
                && _allow_errors_in_distance_to_parent_cbmi.isSelected());
        if (_graphics_export_visible_only_cbmi != null) {
            options.setGraphicsExportVisibleOnly(_graphics_export_visible_only_cbmi.isSelected());
        }
        if ((_rectangular_type_cbmi != null) && _rectangular_type_cbmi.isSelected()) {
            options.setPhylogenyGraphicsType(PHYLOGENY_GRAPHICS_TYPE.RECTANGULAR);
        } else if ((_triangular_type_cbmi != null) && _triangular_type_cbmi.isSelected()) {
            options.setPhylogenyGraphicsType(PHYLOGENY_GRAPHICS_TYPE.TRIANGULAR);
        } else if ((_euro_type_cbmi != null) && _euro_type_cbmi.isSelected()) {
            options.setPhylogenyGraphicsType(PHYLOGENY_GRAPHICS_TYPE.EURO_STYLE);
        } else if ((_rounded_type_cbmi != null) && _rounded_type_cbmi.isSelected()) {
            options.setPhylogenyGraphicsType(PHYLOGENY_GRAPHICS_TYPE.ROUNDED);
        } else if ((_unrooted_type_cbmi != null) && _unrooted_type_cbmi.isSelected()) {
            options.setPhylogenyGraphicsType(PHYLOGENY_GRAPHICS_TYPE.UNROOTED);
        } else if ((_circular_type_cbmi != null) && _circular_type_cbmi.isSelected()) {
            options.setPhylogenyGraphicsType(PHYLOGENY_GRAPHICS_TYPE.CIRCULAR);
        }
        if ((_parse_beast_style_extended_nexus_tags_cbmi != null) && _parse_beast_style_extended_nexus_tags_cbmi.isEnabled()) {
            options.setParseBeastStyleExtendedNexusTags(_parse_beast_style_extended_nexus_tags_cbmi.isSelected());
        }

    }

    private static void setSelected(final JCheckBoxMenuItem item, final boolean selected) {
        if (item != null) {
            item.setSelected(selected);
        }
    }

    /**
     * The inverse of {@link #updateOptions(Options)}: pushes {@code options}'s values OUT to the menu
     * checkboxes/radios so the controls reflect the options (updateOptions reads controls -&gt; options; this
     * writes options -&gt; controls). Uses setSelected (not doClick), so no actions fire. Used by
     * {@link #resetToDefaults()} so the controls match the reset Options instead of clobbering it on the next
     * menu interaction. Must mirror updateOptions's control set exactly -- the reset test flips every control,
     * resets, then runs updateOptions and asserts a default result, so a control missed here fails that test.
     */
    void applyOptionsToMenuStates(final Options options) {
        setSelected(_abbreviate_scientific_names, options.isAbbreviateScientificTaxonNames());
        setSelected(_use_italic_scientific_names_cbmi, options.isUseItalicScientificNames());
        setSelected(_outline_fonts_in_vector_export_cbmi, options.isOutlineFontsInVectorExport());
        setSelected(_transparent_export_background_cbmi, options.isTransparentExportBackground());
        setSelected(_graphics_export_white_background_cbmi, options.isGraphicsExportWhiteBackground());
        setSelected(_color_labels_same_as_parent_branch, options.isColorLabelsSameAsParentBranch());
        setSelected(_show_default_node_shapes_internal_cbmi, options.isShowDefaultNodeShapesInternal());
        setSelected(_show_default_node_shapes_external_cbmi, options.isShowDefaultNodeShapesExternal());
        setSelected(_show_default_node_shapes_for_marked_cbmi, options.isShowDefaultNodeShapesForMarkedNodes());
        setSelected(_show_scale_grid_cbmi, options.isShowScaleGrid());
        setSelected(_show_scale_axis_cbmi, options.isShowScaleAxis());
        setSelected(_show_hpd_bars_cbmi, options.isShowHpdBars());
        setSelected(_show_fossil_range_bars_cbmi, options.isShowFossilRangeBars());
        setSelected(_show_zebra_stripes_cbmi, options.isShowZebraStripes());
        setSelected(_break_long_branches_cbmi, options.isBreakLongBranches());
        setSelected(_show_internal_taxonomy_key_cbmi, options.isShowInternalTaxonomyKey());
        setSelected(_tip_labels_below_columns_cbmi, options.isTipLabelsBelowColumns());
        setSelected(_legend_column_cbmi, options.isReserveLegendColumn());
        setSelected(_reverse_tip_order_cbmi, options.isReverseTipOrder());
        setSelected(_bold_found_labels_cbmi, options.isBoldFoundLabels());
        setSelected(_dim_non_matches_cbmi, options.isDimNonMatches());
        setSelected(_pulse_found_nodes_cbmi, options.isPulseFoundNodes());
        setSelected(_check_for_updates_cbmi, options.isCheckForUpdatesAtLaunch());
        setSelected(_show_scale_cbmi, options.isShowScale());
        setSelected(_show_tree_name_cbmi, options.isShowTreeName());
        setSelected(_show_overview_cbmi, options.isShowOverview());
        setSelected(_show_confidence_stddev_cbmi, options.isShowConfidenceStddev());
        setSelected(_show_mad_confidence_cbmi, options.isShowMadConfidence());
        setSelected(_antialias_export_cbmi, options.isAntialiasExport());
        setSelected(_export_black_and_white_cbmi, options.isExportBlackAndWhite());
        setSelected(_replace_underscores_cbmi, options.isReplaceUnderscoresInNhParsing());
        setSelected(_allow_errors_in_distance_to_parent_cbmi, options.isAllowErrorsInDistanceToParent());
        setSelected(_graphics_export_visible_only_cbmi, options.isGraphicsExportVisibleOnly());
        setSelected(_parse_beast_style_extended_nexus_tags_cbmi, options.isParseBeastStyleExtendedNexusTags());
        setSelected(_label_direction_cbmi, options.getNodeLabelDirection() == NODE_LABEL_DIRECTION.RADIAL);
        // radio groups / tri-states (not simple checkboxes)
        if (_internal_labels_above_branch_rbmi != null) {
            _internal_labels_above_branch_rbmi.setSelected(options.isInternalLabelsAboveBranch());
        }
        if (_internal_labels_right_of_node_rbmi != null) {
            _internal_labels_right_of_node_rbmi.setSelected(!options.isInternalLabelsAboveBranch());
        }
        final boolean lined_up = options.getCladogramType() != CLADOGRAM_TYPE.NON_LINED_UP;
        if (_ext_node_dependent_cladogram_rbmi != null) {
            _ext_node_dependent_cladogram_rbmi.setSelected(lined_up);
        }
        if (_non_lined_up_cladograms_rbmi != null) {
            _non_lined_up_cladograms_rbmi.setSelected(!lined_up);
        }
        final NH_CONVERSION_SUPPORT_VALUE_STYLE nh = options.getNhConversionSupportValueStyle();
        setSelected(_use_brackets_for_conf_in_nh_export_cbmi,
                nh == NH_CONVERSION_SUPPORT_VALUE_STYLE.IN_SQUARE_BRACKETS);
        setSelected(_use_internal_names_for_conf_in_nh_export_cbmi,
                nh == NH_CONVERSION_SUPPORT_VALUE_STYLE.AS_INTERNAL_NODE_NAMES);
        // setSelectedTypeInTypeMenu -> setTypeMenuToAllUnselected dereferences the 6 type items unguarded; match the
        // null-tolerance of the rest of this method (and updateOptions) so a frame without a Type menu can't NPE
        if (_rectangular_type_cbmi != null) {
            setSelectedTypeInTypeMenu(options.getPhylogenyGraphicsType());
        }
    }

    private final static String HIDE_CONTROL_PANEL = "Hide Control Panel";
    private final static String SHOW_CONTROL_PANEL = "Show Control Panel";

    /** The View menu's entry says what it will do. */
    void syncControlPanelItem() {
        if ((_control_panel_item != null) && (getMainPanel() != null)) {
            _control_panel_item.setText(
                    getMainPanel().isControlPanelShown() ? HIDE_CONTROL_PANEL : SHOW_CONTROL_PANEL);
            _control_panel_item.setEnabled(!fullScreen().isOn()); // there is only the tree then
        }
    }

    FullScreen fullScreen() {
        return _full_screen;
    }

    /**
     * Reset to Defaults: returns all display/UI settings to the built-in defaults, the theme to the shipped
     * default (light), the search options and tree style to default, forgets the persisted settings file (so the
     * reset survives a restart), and turns off property-based "Color by" (default palette) on every open tree.
     * Does NOT reload the trees or strip manually applied branch/clade colors (those are tree data / Undo territory).
     */
    void resetToDefaults() {
        // 1. settings: reset the LIVE Options in place against the frame's own configuration (== the baseline
        //    createInstance produced at launch) -- each TreePanel caches this same reference, so an in-place reset
        //    propagates everywhere without a swap
        getOptions().resetToDefaults();
        // 2. push the defaults out to the menu controls, so a later updateOptions() reads defaults, not stale state
        applyOptionsToMenuStates(getOptions());
        // 3. forget the persisted settings so the reset survives the next launch
        if (!_embedded) {
            new GuiPreferences().deleteSettingsFile();
        }
        // 4. theme -> shipped default (FlatLaf light); re-inits the L&F and restyles every open window live
        setDarkMode(false);
        if (getMainPanel() != null) {
            for (final TreePanel tp : getMainPanel().getTreePanels()) {
                tp.showEveryTip(); // Show Only Matches is off again: no tab holds a tip back
            }
            final Options.PHYLOGENY_GRAPHICS_TYPE type = getOptions().getPhylogenyGraphicsType();
            // 5. per-tab: turn property "Color by" OFF (default palette) AND apply the reset tree style to the live
            //    tree -- the TreePanel caches its own graphics type, so resetting Options alone would leave e.g. a
            //    Circular tree still drawn circular
            for (final TreePanel tp : getMainPanel().getTreePanels()) {
                tp.resetColorStateToDefaults(); // also turns ancestral-state pies OFF (per-tab)
                tp.setPhylogenyGraphicsType(type);
                tp.setTreeOrientation(getOptions().getTreeOrientation()); // per-tab: back to the default layout
                tp.setShowInternalDataForThisTab(true); // per-tab: both Display-Data toggles back on
                tp.setShowExternalDataForThisTab(true);
                // per-tab: the alignment goes back off (its shipped default). The shared checkbox follows via
                // resyncFromOptions -> reseedDisplayDataFromCurrentTab below, which re-seeds it from this tab.
                tp.setShowMsa(false);
                // per-tab: branch events are shown where the tree states any, as it opened
                // (the WHOLE tree is asked, as when it opened: a subtree view may show none)
                tp.setShows(DisplayOption.SHOW_BRANCH_EVENTS, tp.wholeTreeHasBranchEvents());
                tp.setShows(DisplayOption.COLOR_BRANCHES, true); // per-tab: the Color-by field paints the branches
                tp.resetTimeAxisToAutoDerive(); // per-tab: drop any Time-Axis override -> back to auto-derive
                tp.resetBranchLengthModeToDefault(); // per-tab: back to the TIME branch-length view (Auspice trees)
                tp.clearAnnotationColumns(); // per-tab: drop any Tools>Annotation Fields selection (fresh install has none)
                tp.setMatrixColumnOrder(MatrixColumnOrder.DEFAULT); // per-tab: back to Clustered (no columns left to move)
                tp.clearCladeBands(); // per-tab: likewise the Tools>Annotate Clades by Rank marks + their legend
                tp.setCladeBoxLabels(false); // per-tab: shaded boxes named in the legend again (the shipped default)
            }
            syncMatrixColumnOrderMenu(); // the View > Order Matrix Columns radios follow the reset
            getMainPanel().setControlPanelShown(true);
            final ControlPanel cp = getMainPanel().getControlPanel();
            if (cp != null) {
                cp.setColorByPropertySelectionToNone();
                cp.setSizeByPropertySelectionToNone();
                cp.setAncestralPieSelectionToNone();
                cp.setBranchLengthsSelectionToTime();
                ClockPlotWindow.resetOptionsToDefaults(); // Regression line on, Internal nodes off
                if (_clock_plot_window != null) {
                    _clock_plot_window.applyOptions();
                }
                // re-seed the always-visible control-panel controls (theme radios + search checkboxes) that hold
                // their own state -- else they stay stale and the search checkboxes clobber the reset on next click
                cp.resyncFromOptions();
                cp.updateZoomButtonsForLayout(); // layout reset to RECTANGULAR/ROOT_LEFT -> H reverts to W, radial labels revert
            }
            final TreePanel current = getMainPanel().getCurrentTreePanel();
            if ((current != null) && (cp != null)) {
                // phylogram is available for the default (rectangular) style when the tree has branch lengths; also
                // reset the P/A/C display type to the (now-default) preference for a branch-length tree, else to
                // cladogram -- mirroring the load-time auto-detect so Reset returns the tree shape to a fresh install
                if (current.isPhyHasBranchLengths()) {
                    cp.setDrawPhylogramEnabled(true);
                    // use the SAME preference-aware policy as the load-time auto-detect, so a SPARSE-branch-length
                    // tree resets to a cladogram (not a degenerate phylogram) exactly as a fresh load would
                    cp.setTreeDisplayType(AptxUtil.preferredDisplayTypeForBranchLengthTree(
                            AptxUtil.isMostlyMeasuredForPhylogram(current.getPhylogeny()),
                            getOptions().getPhylogenyDisplayType()));
                }
                else {
                    cp.setDrawPhylogramEnabled(false);
                    cp.setTreeDisplayType(Options.PHYLOGENY_DISPLAY_TYPE.CLADOGRAM);
                }
            }
            // 6. apply the reset options to the live view (base font + relayout + re-fit + repaint), mirroring
            //    chooseFont()/typeChanged()
            getMainPanel().getTreeFontSet().setBaseFont(getOptions().getBaseFont());
            if (cp != null) {
                cp.displayedPhylogenyMightHaveChanged(true);
                cp.showWhole(); // re-fit: the tree style may have changed (e.g. Circular -> Rectangular)
            }
            if (current != null) {
                current.resetPreferredSize();
                current.updateOvSizes();
            }
        }
        repaint();
    }

    void updateTypeCheckboxes(final Options options, final Object o) {
        setTypeMenuToAllUnselected();
        ((JCheckBoxMenuItem) o).setSelected(true);
    }

    /**
     * Display the about box.
     */
    void about() {
        final JEditorPane pane = new JEditorPane("text/html", buildAboutHtml());
        pane.setEditable(false);
        pane.setOpaque(false);
        pane.setBorder(null);
        // render the HTML in the dialog's own font, not the JEditorPane default serif
        pane.putClientProperty(JEditorPane.HONOR_DISPLAY_PROPERTIES, Boolean.TRUE);
        final Font base = UIManager.getFont("Label.font");
        if (base != null) {
            pane.setFont(base);
        }
        pane.addHyperlinkListener(e -> {
            if (e.getEventType() == HyperlinkEvent.EventType.ACTIVATED) {
                try {
                    AptxUtil.openWebsite(e.getDescription());
                }
                catch (final IOException ex) {
                    ForesterUtil.printErrorMessage(AptxConstants.PRG_NAME, ex.toString());
                }
            }
        });
        JOptionPane.showMessageDialog(null, pane, AptxConstants.PRG_NAME, JOptionPane.PLAIN_MESSAGE, aboutLogo());
    }

    /** The About-box content as an HTML fragment (program info, environment, and the main reference), with clickable
     *  links to the website, the source repository, and the phyloXML paper. Extracted so it is testable, and so its
     *  content stays independent of the dialog chrome. */
    static String buildAboutHtml() {
        final StringBuilder a = new StringBuilder("<html><body>");
        a.append("<b>Archaeopteryx</b><br>");
        a.append("Version ").append(AptxConstants.VERSION).append("<br>");
        a.append("Copyright &copy; 2026 Christian M Zmasek<br>");
        a.append("All Rights Reserved<br>");
        a.append("License: GNU General Public License version 3 (GPL3)<br>");
        a.append("Last modified: ").append(AptxConstants.PRG_DATE).append("<br>");
        a.append("Based on: ").append(escapeHtml(ForesterUtil.getForesterLibraryInformation())).append("<br>");
        a.append("phyloXML version: ").append(escapeHtml(ForesterConstants.PHYLO_XML_VERSION)).append("<br>");
        a.append("<br>");
        a.append("Website: <a href=\"").append(AptxConstants.APTX_WEB_SITE).append("\">")
                .append(AptxConstants.APTX_WEB_SITE).append("</a><br>");
        a.append("Source (GitHub): <a href=\"").append(AptxConstants.APTX_GITHUB).append("\">")
                .append(AptxConstants.APTX_GITHUB).append("</a><br>");
        a.append("<br>");
        if (!ForesterUtil.isEmpty(ForesterUtil.JAVA_VERSION) && !ForesterUtil.isEmpty(ForesterUtil.JAVA_VENDOR)) {
            a.append("[your Java version: ").append(escapeHtml(ForesterUtil.JAVA_VERSION)).append(" ")
                    .append(escapeHtml(ForesterUtil.JAVA_VENDOR)).append("]<br>");
        }
        if (!ForesterUtil.isEmpty(ForesterUtil.OS_NAME) && !ForesterUtil.isEmpty(ForesterUtil.OS_ARCH)
                && !ForesterUtil.isEmpty(ForesterUtil.OS_VERSION)) {
            a.append("[your OS: ").append(escapeHtml(ForesterUtil.OS_NAME)).append(" ")
                    .append(escapeHtml(ForesterUtil.OS_ARCH)).append(" ")
                    .append(escapeHtml(ForesterUtil.OS_VERSION)).append("]<br>");
        }
        final Runtime rt = java.lang.Runtime.getRuntime();
        final long free_memory = rt.freeMemory() / 1000000;
        final long total_memory = rt.totalMemory() / 1000000;
        a.append("[free memory: ").append(free_memory).append("MB, total memory: ").append(total_memory)
                .append("MB]<br>");
        a.append("[locale: ").append(escapeHtml(Locale.getDefault().toString())).append("]<br>");
        a.append("<br>");
        a.append("References:<br>");
        a.append("<a href=\"").append(AptxConstants.PHYLOXML_REFERENCE_URL).append("\">")
                .append(AptxConstants.PHYLOXML_REFERENCE_SHORT).append("</a><br>");
        a.append("<br>");
        a.append("Comments: ").append(AptxConstants.AUTHOR_EMAIL);
        a.append("</body></html>");
        return a.toString();
    }

    /** Minimal HTML escaping for the dynamic (system-derived) values interpolated into the About box. */
    private static String escapeHtml(final String s) {
        if (s == null) {
            return "";
        }
        return s.replace("&", "&amp;").replace("<", "&lt;").replace(">", "&gt;");
    }

    /** The bundled Archaeopteryx logo for the About box, or {@code null} if the image is missing (best-effort: the
     *  dialog then simply shows without it). Serves a HiDPI-aware image: the icon stays ~128pt but AWT picks the
     *  @2x (256px) variant on a Retina/2x display, so it stays crisp. */
    static javax.swing.Icon aboutLogo() {
        try {
            final java.awt.image.BufferedImage base = readImage("/resources/images/archaeopteryx-logo.png");
            if (base == null) {
                return null;
            }
            final java.awt.image.BufferedImage x2 = readImage("/resources/images/archaeopteryx-logo@2x.png");
            final java.awt.Image image = (x2 != null)
                    ? new java.awt.image.BaseMultiResolutionImage(base, x2) // base = logical (128pt) size; x2 on HiDPI
                    : base;
            return new javax.swing.ImageIcon(image);
        }
        catch (final Exception e) {
            return null; // best-effort: the About box just shows without a logo
        }
    }

    private static java.awt.image.BufferedImage readImage(final String resource) throws java.io.IOException {
        try (final java.io.InputStream in = MainFrame.class.getResourceAsStream(resource)) {
            return (in == null) ? null : javax.imageio.ImageIO.read(in);
        }
    }

    /** Read-only, selectable, scrolling view of {@link AlgorithmReferences} -- extracted so it is testable. */
    static JScrollPane buildReferencesView() {
        final JTextArea ta = new JTextArea(AlgorithmReferences.asText());
        ta.setEditable(false);
        ta.setLineWrap(true);
        ta.setWrapStyleWord(true);
        ta.setCaretPosition(0);
        ta.setBorder(BorderFactory.createEmptyBorder(8, 10, 8, 10));
        final JScrollPane scroller = new JScrollPane(ta, JScrollPane.VERTICAL_SCROLLBAR_AS_NEEDED,
                JScrollPane.HORIZONTAL_SCROLLBAR_NEVER);
        // A comfortable, conservative size (well within any usable screen); the dialog is resizable and the
        // list scrolls, so citations are always reachable and copyable.
        scroller.setPreferredSize(new Dimension(620,
                Math.min(520, ta.getPreferredSize().height + 24)));
        return scroller;
    }

    void showReferences() {
        final JOptionPane pane = new JOptionPane(buildReferencesView(), JOptionPane.PLAIN_MESSAGE,
                JOptionPane.DEFAULT_OPTION);
        final JDialog dialog = pane.createDialog(this, "References");
        dialog.setResizable(true);
        dialog.setVisible(true);
        dialog.dispose();
    }

    static JMenu createMenu(final String title, final Configuration conf) {
        return new JMenu(title);
    }

    static void cycleOverview(final Options op, final TreePanel tree_panel) {
        switch (op.getOvPlacement()) {
            case LOWER_LEFT:
                op.setOvPlacement(Options.OVERVIEW_PLACEMENT_TYPE.UPPER_LEFT);
                break;
            case LOWER_RIGHT:
                op.setOvPlacement(Options.OVERVIEW_PLACEMENT_TYPE.LOWER_LEFT);
                break;
            case UPPER_LEFT:
                op.setOvPlacement(Options.OVERVIEW_PLACEMENT_TYPE.UPPER_RIGHT);
                break;
            case UPPER_RIGHT:
                op.setOvPlacement(Options.OVERVIEW_PLACEMENT_TYPE.LOWER_RIGHT);
                break;
            default:
                throw new RuntimeException("unknown placement: " + op.getOvPlacement());
        }
        if (tree_panel != null) {
            tree_panel.updateOvSettings();
        }
    }

    static void exceptionOccuredDuringSaveAs(final Exception e, final TreePanel tp, final Component comp) {
        try {
            tp.setArrowCursor();
        } catch (final Exception ex) {
            // Do nothing.
        }
        JOptionPane.showMessageDialog(comp, "Exception" + e, "Error during File|SaveAs", JOptionPane.ERROR_MESSAGE);
    }



    static void exportPhylogenyToPdf(final String file_name,
                                     final Options opts,
                                     final TreePanel tp,
                                     final Component comp) {

        String pdf_written_to = "";
        boolean error = false;
        try {
            if (opts.isExportUseFixedSize()) {
                // "Export at a fixed size": the PDF page is exactly the configured point size; the tree is laid out
                // to fill it and the on-screen layout is restored afterwards.
                final ExportSizeSpec spec = opts.exportSizeSpec();
                final int[] token = tp.layoutForExportSize(spec.layoutWidthPt(), spec.layoutHeightPt());
                try {
                    pdf_written_to = PdfExporter.writePhylogenyToPdfExactSize(file_name, tp, spec.layoutWidthPt(),
                            spec.layoutHeightPt(), opts.isGraphicsExportWhiteBackground());
                } finally {
                    tp.restoreLayoutAfterExport(token);
                }
            } else {
                pdf_written_to = PdfExporter.writePhylogenyToPdf(file_name, tp, tp.getWidth(), tp.getHeight(),
                        opts.isGraphicsExportWhiteBackground());
            }
        } catch (final IOException e) {
            error = true;
            JOptionPane.showMessageDialog(comp, e.getMessage(), "Error", JOptionPane.ERROR_MESSAGE);
        }
        if (!error) {
            if (!ForesterUtil.isEmpty(pdf_written_to)) {
                JOptionPane.showMessageDialog(comp,
                        "Wrote graphics file:\n\n" + pdf_written_to,
                        "Graphics Export",
                        JOptionPane.INFORMATION_MESSAGE);
            } else {
                JOptionPane.showMessageDialog(comp,
                        "There was an unknown problem when attempting to write to PDF file: \""
                                + file_name + "\"",
                        "Error",
                        JOptionPane.ERROR_MESSAGE);
            }
        }
    }

    static void updateScreenTextAntialias(final List<TreePanel> treepanels) {
        for (final TreePanel tree_panel : treepanels) {
            tree_panel.setTextAntialias();
        }
    }

    /**
     * Show Only Matches narrows the tree for the picture only: a menu entry gets the WHOLE tree, unless it is a
     * switch of how the tree is shown or one of the entries that look at the picture (a fit, a picture file, the
     * tables of the tips shown, the help). A new entry is on the safe side without being listed: a tool that edits,
     * roots or writes the tree must see every tip. The tree is narrowed again when the entry's work is over
     * ({@link TreePanel#workOnWholeTree()}).
     */
    private void wholeTreeFor(final Object item) {
        final TreePanel tp = getCurrentTreePanel();
        if ((tp == null) || !tp.isTipFilterOn() || looksAtThePictureOnly(item)) {
            return;
        }
        tp.workOnWholeTree();
    }

    /** The menu entries that leave the tree alone and may see it narrowed ({@link #wholeTreeFor}). */
    boolean looksAtThePictureOnly(final Object item) {
        if ((item instanceof JCheckBoxMenuItem) || (item instanceof JRadioButtonMenuItem)) {
            return true;
        }
        for (final Object view : new Object[] { _exit_item, _fit_to_window_item, _control_panel_item, _full_screen_item,
                _clustergram_item, _find_next_hit_item, _find_prev_hit_item, _about_item, _keyboard_shortcuts_item,
                _cheat_sheet_item, _references_item, _help_item, _website_item, _aptxjs_website_item,
                _update_available_item, _write_to_pdf_item, _write_to_jpg_item, _write_to_tif_item, _write_to_png_item,
                _copy_image_to_clipboard_item, _write_to_svg_item, _write_to_eps_item, _export_seqs_fasta_item,
                _export_node_data_item, _clade_bands_jmi, _annotation_columns_jmi, _undo_item, _redo_item, _open_item,
                _new_item, _close_item, _load_species_tree_item }) {
            if ((view != null) && (view == item)) {
                return true;
            }
        }
        return false;
    }

    static boolean writeAsNewHampshire(final TreePanel tp, final Options op, boolean exception, final File file) {
        try {
            final PhylogenyWriter writer = new PhylogenyWriter();
            final IOException[] failed = { null }; // a tree file holds every tip, whatever Show Only Matches shows
            tp.readWholeTree(() -> {
                try {
                    writer.toNewHampshire(tp.getPhylogeny(), true, op.getNhConversionSupportValueStyle(), file);
                } catch (final IOException e) {
                    failed[0] = e;
                }
                return null;
            });
            if (failed[0] != null) {
                throw failed[0];
            }
        } catch (final Exception e) {
            exception = true;
            exceptionOccuredDuringSaveAs(e, tp, tp);
        }
        return exception;
    }

    static boolean writeAsNexus(final TreePanel tp, final Options op, boolean exception, final File file) {
        try {
            final PhylogenyWriter writer = new PhylogenyWriter();
            final IOException[] failed = { null };
            tp.readWholeTree(() -> {
                try {
                    writer.toNexus(file, tp.getPhylogeny(), op.getNhConversionSupportValueStyle());
                } catch (final IOException e) {
                    failed[0] = e;
                }
                return null;
            });
            if (failed[0] != null) {
                throw failed[0];
            }
        } catch (final Exception e) {
            exception = true;
            exceptionOccuredDuringSaveAs(e, tp, tp);
        }
        return exception;
    }

    static boolean writeAsPhyloXml(final TreePanel tp, final Options op, boolean exception, final File file) {
        try {
            tp.syncTimeAxisConfigToTree(); // embed the per-tree Time-Axis config (only if it deviates from auto-derive)
            tp.syncFigureToTree(); // ...and the figure, so reopening the file gives back what was on screen
            final PhylogenyWriter writer = new PhylogenyWriter();
            final IOException[] failed = { null };
            tp.readWholeTree(() -> {
                try {
                    writer.toPhyloXML(file, tp.getPhylogeny(), 0);
                } catch (final IOException e) {
                    failed[0] = e;
                }
                return null;
            });
            if (failed[0] != null) {
                throw failed[0];
            }
        } catch (final Exception e) {
            exception = true;
            exceptionOccuredDuringSaveAs(e, tp, tp);
        }
        return exception;
    }

    static void writePhylogenyToGraphicsFile(final String file_name,
                                             final GraphicsExportType type,
                                             final MainPanel mp,
                                             final Component comp,
                                             final Container contentpane) {
        final TreePanel tp = mp.getCurrentTreePanel();
        final Options opts = mp.getOptions();
        String file_written_to = "";
        boolean error = false;
        try {
            if (opts.isExportUseFixedSize()) {
                // "Export at a fixed size": render at exactly the configured physical/pixel size; the tree is
                // laid out to fill that frame and the on-screen layout is restored, all inside this call.
                file_written_to = AptxUtil.writePhylogenyToGraphicsFileAtSize(file_name, tp, type, opts,
                        opts.exportSizeSpec());
            } else {
                tp.calcParametersForPainting(tp.getWidth(), tp.getHeight());
                file_written_to = AptxUtil.writePhylogenyToGraphicsFile(file_name, tp.getWidth(), tp.getHeight(),
                        tp, mp.getControlPanel(), type, opts);
            }
        } catch (final IOException e) {
            error = true;
            JOptionPane.showMessageDialog(comp, e.getMessage(), "Error", JOptionPane.ERROR_MESSAGE);
        }
        if (!error) {
            if ((file_written_to != null) && (file_written_to.length() > 0)) {
                JOptionPane.showMessageDialog(comp,
                        "Wrote graphics file:\n\n" + file_written_to,
                        "Graphics Export",
                        JOptionPane.INFORMATION_MESSAGE);
            } else {
                JOptionPane.showMessageDialog(comp,
                        "There was an unknown problem when attempting to write to an image file: \""
                                + file_name + "\"",
                        "Error",
                        JOptionPane.ERROR_MESSAGE);
            }
        }
        contentpane.repaint();
    }

    /** Outcome of a Copy-Image-to-Clipboard attempt; kept UI-free so the decision logic is unit-testable. */
    enum ClipboardCopyResult {
        COPIED, NO_TREE, CLIPBOARD_UNAVAILABLE
    }

    /** Testable core of File -> Copy Image to Clipboard: renders the current tree onto {@code clipboard} and
     *  reports what happened. No dialogs, no reference to the system clipboard, so a test can drive it with a
     *  private clipboard. */
    ClipboardCopyResult copyImageToClipboard(final Clipboard clipboard) {
        final TreePanel tp = getCurrentTreePanel();
        if ((tp == null) || (tp.getPhylogeny() == null) || tp.getPhylogeny().isEmpty()) {
            return ClipboardCopyResult.NO_TREE;
        }
        try {
            return AptxUtil.copyPhylogenyImageToClipboard(tp, getOptions(), clipboard, null)
                    ? ClipboardCopyResult.COPIED : ClipboardCopyResult.NO_TREE;
        } catch (final RuntimeException | OutOfMemoryError ex) {
            // best-effort: clipboard busy/owned (IllegalStateException), headless/denied (Headless/Security), an
            // unexpected rendering failure, or an OutOfMemoryError -- rendering now uses the raster-export scale
            // (default 4x), so a large tree can request a big bitmap (bounded by renderPhylogenyToImage's 100 MP
            // cap) and OOM on a small heap. A single failed allocation is recoverable once dropped, so catch it too
            // rather than let it escape onto the EDT; the oversized image is unreferenced on return.
            return ClipboardCopyResult.CLIPBOARD_UNAVAILABLE;
        }
    }

    /** File -> Copy Image to Clipboard: render the current tree as an (opaque) image and put it on the system
     *  clipboard, ready to paste into a document or slide. Silent on success (the paste is the feedback);
     *  warns only when there is no tree or the clipboard is unavailable. */
    void copyImageToClipboard() {
        final Clipboard clipboard;
        try {
            clipboard = Toolkit.getDefaultToolkit().getSystemClipboard();
        } catch (final RuntimeException ex) {
            // getSystemClipboard can throw HeadlessException / SecurityException
            JOptionPane.showMessageDialog(this, "The clipboard is currently unavailable; please try again.",
                    "Copy Image", JOptionPane.WARNING_MESSAGE);
            return;
        }
        switch (copyImageToClipboard(clipboard)) {
            case NO_TREE:
                JOptionPane.showMessageDialog(this, "There is no tree to copy.", "Copy Image",
                        JOptionPane.WARNING_MESSAGE);
                break;
            case CLIPBOARD_UNAVAILABLE:
                JOptionPane.showMessageDialog(this,
                        "The image could not be copied; the clipboard may be busy, or the figure may be too large "
                                + "to copy at the current export resolution (lower it in Options). Please try again.",
                        "Copy Image", JOptionPane.WARNING_MESSAGE);
                break;
            case COPIED:
                break; // silent success
        }
    }

    /** File -> Export Sequences (FASTA): write the current tree's tip molecular sequences as FASTA. */
    void exportSequencesAsFasta() {
        final Phylogeny phy = currentPhylogenyForExport();
        if (phy != null) {
            final ExportScope scope = chooseExportTips(phy);
            if (scope == null) {
                return; // cancelled
            }
            final String fasta = NodeDataExporter.toFasta(scope.tips);
            final int records = NodeDataExporter.fastaRecordCount(fasta);
            writeDataExportToFile(fasta, "molecular sequences (FASTA)", records, scope.description,
                    suggestedExportName(phy, ".fasta", scope.restricted ? records : -1), null);
        }
    }

    /** File -> Export Node Data (TSV): write the current tree's tip data as a tab-separated table. */
    void exportNodeDataAsTsv() {
        final Phylogeny phy = currentPhylogenyForExport();
        if (phy != null) {
            final ExportScope scope = chooseExportTips(phy);
            if (scope == null) {
                return; // cancelled
            }
            final String note = NodeDataExporter.tipNamesFormUniqueKey(scope.tips) ? null
                    : "Some tip names are blank or duplicated, so a \"node_id\" column was added as the unique key.";
            // one row per tip, so the row count is the size of the chosen scope
            final int rows = scope.tips.size();
            writeDataExportToFile(NodeDataExporter.toNodeDataTsv(scope.tips), "node-data rows (TSV)", rows,
                    scope.description, suggestedExportName(phy, ".tsv", scope.restricted ? rows : -1), note);
        }
    }

    /**
     * File -> Import Annotations (CSV/TSV): read a tip-keyed CSV or TSV table and write its columns onto the
     * matching external nodes. The user picks the key column and the tip attribute to match it against (tip name /
     * sequence accession / taxonomy id / taxonomy scientific name), with a live dry-run preview of the join before
     * committing. Recognized columns fill the taxonomy/sequence fields; any other column becomes a node property
     * usable for column coloring / annotation columns.
     */
    void importAnnotations() {
        final Phylogeny phy = currentPhylogenyForExport();
        if (phy == null) {
            return;
        }
        final JFileChooser fc = new JFileChooser();
        fc.setMultiSelectionEnabled(false);
        fc.setDialogTitle("Import Metadata (CSV/TSV)");
        fc.setFileFilter(new FileNameExtensionFilter("Metadata tables (*.csv, *.tsv, *.txt)", "csv", "tsv", "txt"));
        if (getCurrentDir(DirectoryPreferences.Category.OPEN) != null) {
            fc.setCurrentDirectory(getCurrentDir(DirectoryPreferences.Category.OPEN));
        }
        if (fc.showOpenDialog(this) != JFileChooser.APPROVE_OPTION) {
            return;
        }
        final File file = fc.getSelectedFile();
        if (file == null) {
            return;
        }
        setCurrentDir(DirectoryPreferences.Category.OPEN, fc.getCurrentDirectory());
        final String text;
        try {
            text = Files.readString(file.toPath());
        }
        catch (final IOException e) {
            JOptionPane.showMessageDialog(this, "Failed to read " + file + ":\n" + e.getMessage(), "Read Failed",
                    JOptionPane.ERROR_MESSAGE);
            return;
        }
        importAnnotationsFromText(phy, text, file.getName(), file.getAbsolutePath(), false);
    }

    /**
     * File -> Import Annotations from URL: fetch a CSV/TSV from a URL (e.g. a Google Sheet "published to the web as
     * CSV") and run the same import dialog. Reads the whole body (so a quoted field may span lines).
     */
    void importAnnotationsFromUrl() {
        final Phylogeny phy = currentPhylogenyForExport();
        if (phy == null) {
            return;
        }
        final String url = JOptionPane.showInputDialog(this,
                "Enter a CSV/TSV URL (e.g. a Google Sheet published to the web as CSV):",
                "Import Metadata from URL", JOptionPane.PLAIN_MESSAGE);
        if (ForesterUtil.isEmpty(url)) {
            return;
        }
        final String text;
        try {
            text = readImportAddress(url.trim()); // full body (preserves newlines inside quoted fields)
        }
        catch (final Exception e) {
            JOptionPane.showMessageDialog(this, importFailureText("Failed to fetch ", url.trim(), e),
                    "Fetch Failed", JOptionPane.ERROR_MESSAGE);
            return;
        }
        importAnnotationsFromText(phy, text, url.trim(), url.trim(), true);
    }

    /**
     * Shared back-end for the file and URL import sources: validate, show the config dialog, apply, report, and
     * remember the import (source {@code reimport_locator} + column mapping) on the tree for one-click Re-import.
     */
    private void importAnnotationsFromText(final Phylogeny phy, final String text, final String display_name,
            final String reimport_locator, final boolean is_url) {
        try {
            NodeDataImporter.parseTable(text); // validate up front so a bad source shows an error, not an empty dialog
        }
        catch (final IllegalArgumentException e) {
            JOptionPane.showMessageDialog(this, "This does not look like a CSV/TSV table:\n" + e.getMessage(),
                    "Import Failed", JOptionPane.ERROR_MESSAGE);
            return;
        }
        final ImportChoice choice = showImportChoice(phy, text);
        if (choice == null) {
            return;
        }
        final NodeDataImporter.ImportResult result = importAnnotationsAndRefit(phy, choice._table, choice._key_col,
                choice._match_by, choice._plan, display_name);
        final TreePanel tp = getCurrentTreePanel();
        // Only remember/persist the profile when the import ACTUALLY annotated tips -- mirrors the undo + setEdited
        // gating in importAnnotationsAndRefit. A confirmed 0-match import (wrong key/attribute) must not clobber a good
        // prior profile (un-undoably, since no checkpoint was taken) nor mark the tree dirty for a no-op change.
        if ((tp != null) && (result.getTipsAnnotated() > 0)) {
            final NodeDataImporter.ImportProfile profile = NodeDataImporter.ImportProfile.from(choice._table,
                    choice._key_col, choice._match_by, choice._plan, reimport_locator, is_url);
            tp.setLastImportProfile(profile); // enable one-click Re-import this session
            NodeDataImporter.writeProfileToTree(phy, profile); // ...and persist it with the tree (survives save/reload)
        }
        final int type = result.getWarnings().isEmpty() ? JOptionPane.INFORMATION_MESSAGE : JOptionPane.WARNING_MESSAGE;
        JOptionPane.showMessageDialog(this, "Imported from " + display_name + ":\n\n" + result.summary(),
                "Import Complete", type);
    }

    /**
     * File -> Re-import Annotations: re-fetch the tree's last import source (file or URL) and re-apply the same key
     * column, match attribute, and column include/rename mapping with one click -- so you can edit your sheet/file
     * and pull the changes in without walking the dialog again. The mapping is keyed by header name, so it survives
     * the source gaining or reordering rows/columns.
     */
    void reimportAnnotations() {
        final Phylogeny phy = currentPhylogenyForExport();
        if (phy == null) {
            return;
        }
        final TreePanel tp = getCurrentTreePanel();
        final NodeDataImporter.ImportProfile profile = (tp != null) ? tp.getLastImportProfile() : null;
        if (profile == null) {
            JOptionPane.showMessageDialog(this,
                    "No metadata import to repeat for this tree.\nUse \"Import Metadata (CSV/TSV)…\" first.",
                    "Nothing to Re-import", JOptionPane.INFORMATION_MESSAGE);
            return;
        }
        final NodeDataImporter.ImportResult result;
        try {
            result = reimportAnnotationsAndRefit(phy, profile);
        }
        catch (final IOException e) {
            // a tree saved by an older version, or by somebody else, may carry an address that is refused
            JOptionPane.showMessageDialog(this, importFailureText("Failed to re-read ", profile.getSource(), e),
                    "Re-import Failed", JOptionPane.ERROR_MESSAGE);
            return;
        }
        catch (final IllegalArgumentException e) {
            JOptionPane.showMessageDialog(this, "The source is no longer a valid CSV/TSV table:\n" + e.getMessage(),
                    "Re-import Failed", JOptionPane.ERROR_MESSAGE);
            return;
        }
        final String name = importSourceDisplayName(profile);
        if (result.getTipsAnnotated() == 0) {
            // a one-click re-import has no dialog/preview, so a 0-match (e.g. the edited source broke the key column)
            // must not look like success -- the tree was left unchanged
            JOptionPane.showMessageDialog(this,
                    "Re-imported from " + name + ", but no rows matched a tip — the tree was not changed.\n\n"
                            + "Check the key column / match attribute against the edited source (use \"Import "
                            + "Metadata (CSV/TSV)…\" to reconfigure).\n\n" + result.summary(),
                    "Re-import: Nothing Matched", JOptionPane.WARNING_MESSAGE);
            return;
        }
        final int type = result.getWarnings().isEmpty() ? JOptionPane.INFORMATION_MESSAGE : JOptionPane.WARNING_MESSAGE;
        JOptionPane.showMessageDialog(this, "Re-imported from " + name + ":\n\n" + result.summary(),
                "Re-import Complete", type);
    }

    /**
     * UI-free re-import (so it is unit-testable without the dialogs): re-fetch the profile's source (file or URL),
     * parse it with the remembered delimiter, resolve the profile's key column + column mapping against the fresh
     * table (by header name), and apply.
     *
     * @throws IOException if the source cannot be re-read; {@code IllegalArgumentException} if it no longer parses
     */
    NodeDataImporter.ImportResult reimportAnnotationsAndRefit(final Phylogeny phy,
            final NodeDataImporter.ImportProfile profile) throws IOException {
        final String text = profile.isUrl() ? readImportAddress(profile.getSource())
                : Files.readString(java.nio.file.Path.of(profile.getSource()));
        final NodeDataImporter.Table table = NodeDataImporter.parseTable(text, profile.getDelimiter());
        return importAnnotationsAndRefit(phy, table, profile.keyColumn(table), profile.getMatchBy(),
                profile.columnPlan(table), importSourceDisplayName(profile));
    }

    /**
     * The table at a web address, for Import Metadata from URL and its Re-import: the ONE place either fetches.
     * An address carrying a user name or password is refused before anything is sent
     * ({@link NodeDataImporter#addressCarriesCredentials}).
     *
     * @throws IOException with {@link NodeDataImporter#CREDENTIALS_IN_ADDRESS} for a refused address, else what
     *         the fetch reports
     */
    static String readImportAddress(final String address) throws IOException {
        if (NodeDataImporter.addressCarriesCredentials(address)) {
            throw new IOException(NodeDataImporter.CREDENTIALS_IN_ADDRESS);
        }
        return ForesterUtil.readUrlToString(address);
    }

    /** What the user is told when a metadata source could not be read: the source and the reason -- but for a
     *  refused address the reason ALONE, since repeating the address would put its password on the screen. */
    static String importFailureText(final String lead, final String source, final Exception e) {
        if (NodeDataImporter.CREDENTIALS_IN_ADDRESS.equals(e.getMessage())) {
            return NodeDataImporter.CREDENTIALS_IN_ADDRESS;
        }
        return lead + source + ":\n" + e.getMessage();
    }

    /** A short display name for a profile's source: the URL as-is, or a file's base name. */
    private static String importSourceDisplayName(final NodeDataImporter.ImportProfile profile) {
        return profile.isUrl() ? profile.getSource() : new File(profile.getSource()).getName();
    }

    /** The Order Matrix Columns mode a menu item stands for, or null when {@code source} is not one of them. */
    MatrixColumnOrder.Mode matrixOrderModeOf(final Object source) {
        for (final java.util.Map.Entry<MatrixColumnOrder.Mode, JRadioButtonMenuItem> e : _matrix_order_items.entrySet()) {
            if (e.getValue() == source) {
                return e.getKey();
            }
        }
        return null;
    }

    /** View > Order Matrix Columns: set the CURRENT tab's mode (each tab keeps its own) and re-order its matrix. */
    void setMatrixColumnOrderForCurrentTab(final MatrixColumnOrder.Mode mode) {
        final TreePanel tp = getCurrentTreePanel();
        if (tp != null) {
            tp.setMatrixColumnOrder(mode);
            tp.repaint(); // a permutation of the same columns: same widths, so no re-fit
        }
        syncMatrixColumnOrderMenu();
    }

    /**
     * Makes the radio items show the CURRENT tab's mode (the default when there is no tab). Called on every tab switch,
     * after anything that changes a tab's mode, and after Reset to Defaults; setSelected fires no action, so this can
     * never re-order anything by itself.
     */
    void syncMatrixColumnOrderMenu() {
        final TreePanel tp = getCurrentTreePanel();
        final MatrixColumnOrder.Mode mode = (tp != null) ? tp.getMatrixColumnOrder() : MatrixColumnOrder.DEFAULT;
        final JRadioButtonMenuItem item = _matrix_order_items.get(mode);
        if (item != null) {
            item.setSelected(true);
        }
    }

    /**
     * View -> Clustergram: one click to build the dendrogram-beside-a-heat-map figure. Forces a rectangular,
     * root-on-left, tip-aligned layout and auto-builds the annotation columns from the tree's own per-tip data: the
     * numeric fields become one shared-scale heat-map MATRIX, ordered by the tab's View -> Order Matrix Columns mode;
     * the categorical fields become colour strips (a field that cannot be coloured -- the same value on every tip --
     * is left out). Root on the left, the tip labels sit between the tree and the matrix. The vertical-only "Tip
     * Labels Below Columns" option is left as the user set it: it does nothing in this layout, and setting it here would
     * silently reconfigure the root-top/bottom ones. Display-only: Undo is N/A, and every setting it flips is already
     * covered by Reset to Defaults (no new Options field).
     */
    void applyClustergramPreset() {
        final TreePanel tp = getCurrentTreePanel();
        if (tp == null) {
            return;
        }
        final Phylogeny phy = tp.getPhylogeny();
        if ((phy == null) || phy.isEmpty()) {
            return;
        }
        final java.util.List<AnnotationColumns.ColumnSpec> specs = clustergramColumnSpecs(phy);
        if (specs.isEmpty()) {
            JOptionPane.showMessageDialog(this,
                    "This tree has no per-tip data to put in the heat map.\n\nUse File → Import Metadata (CSV/TSV) "
                            + "to add columns, then run Clustergram again.",
                    "Clustergram", JOptionPane.INFORMATION_MESSAGE);
            return;
        }
        // clustergramColumnSpecs gives the TABLE order (the pure building block); the tab's View > Order Matrix Columns
        // mode then orders the matrix -- Clustered by default. A tab in Manual gets the table order to start from.
        tp.setAnnotationColumns(MatrixColumnOrder.apply(specs, tp.getMatrixColumnOrder(), phy));
        syncMatrixColumnOrderMenu();
        // a rectangular, root-on-left, tip-aligned tree: the dendrogram, its tip labels, then the matrix
        getOptions().setPhylogenyGraphicsType(PHYLOGENY_GRAPHICS_TYPE.RECTANGULAR);
        tp.setPhylogenyGraphicsType(PHYLOGENY_GRAPHICS_TYPE.RECTANGULAR);
        tp.setTreeOrientation(Options.TREE_ORIENTATION.ROOT_LEFT); // this tab only; other tabs keep theirs
        getOptions().setTreeOrientation(Options.TREE_ORIENTATION.ROOT_LEFT); // ... and the default for new tabs
        applyOptionsToMenuStates(getOptions()); // keep the menus / Settings dialog in step with the Options above
        tp.getControlPanel().setTreeDisplayType(Options.PHYLOGENY_DISPLAY_TYPE.ALIGNED_PHYLOGRAM); // align tips -> clean grid
        // NB: display-only -- do NOT setEdited(true): nothing here is saved to the tree file, and setEdited would both
        // pop a spurious save prompt and clear the redo stack (the undo safety net). Sibling display toggles don't either.
        final ControlPanel cp = tp.getControlPanel();
        cp.updateZoomButtonsForLayout();
        // the preset sets the style + orientation directly (not through typeChanged), so the control panel's
        // five-way layout row would otherwise stay lit on whatever was chosen before -- root-top or circular, say,
        // while the clustergram is drawn root-on-left
        cp.syncLayoutButtons();
        cp.displayedPhylogenyMightHaveChanged(true); // recompute the label/column extents for the swapped layout
        cp.showWhole(); // re-fit for the vertical extent (a plain repaint would leave the old scroll extent)
        tp.repaint();
    }

    /**
     * The annotation columns a Clustergram builds from a tree's data: every numeric field as a shared-scale heat-map
     * MATRIX (nearest the tips -> the dendrogram sits directly on the grid), then every categorical field as a color
     * strip. Empty when the tree carries no color-able per-tip properties. Pure + testable.
     */
    static java.util.List<AnnotationColumns.ColumnSpec> clustergramColumnSpecs(final Phylogeny phy) {
        final java.util.List<String> colorable = PropertyColorScheme.colorableRefs(phy); // scan the tree ONCE
        final java.util.List<String> numeric = PropertyColorScheme.numericRefs(phy, colorable);
        // Columns lay out in the SOURCE's own order, NOT in the order the two ref lists arrive in. Those come from
        // colorableRefs, which ranks Color-by CANDIDATES by priority, tier and score (PropertyColorScheme.VIS_ORDER:
        // a covered rank above species first) -- for a
        // 40-gene presence/absence matrix that lays the columns out by an invisible "interestingness" score, which
        // scatters the author's grouping and is not an order a reader can predict or control. The file's (or the
        // imported table's) own column order is the one thing the person preparing the data does control.
        // See TreePanelUtil.propertyRefsInSourceOrder: layout order and candidate order deliberately differ here.
        final java.util.List<String> source_order = TreePanelUtil.propertyRefsInSourceOrder(phy);
        final java.util.List<AnnotationColumns.ColumnSpec> specs = new java.util.ArrayList<>();
        for (final String ref : MatrixColumnOrder.inSourceOrder(numeric, source_order)) {
            specs.add(new AnnotationColumns.ColumnSpec(ref, AnnotationColumns.Type.MATRIX));
        }
        for (final String ref : MatrixColumnOrder.inSourceOrder(colorable, source_order)) {
            if (!numeric.contains(ref)) {
                specs.add(new AnnotationColumns.ColumnSpec(ref, AnnotationColumns.Type.COLOR_STRIP));
            }
        }
        return specs;
    }


    /** The user's choices from the import config dialog: which table (a given delimiter), key column, match attribute, and column plan. */
    private static final class ImportChoice {

        private final NodeDataImporter.Table      _table;
        private final int                         _key_col;
        private final NodeDataImporter.MatchBy     _match_by;
        private final NodeDataImporter.ColumnPlan _plan;

        private ImportChoice(final NodeDataImporter.Table table, final int key_col,
                final NodeDataImporter.MatchBy match_by, final NodeDataImporter.ColumnPlan plan) {
            _table = table;
            _key_col = key_col;
            _match_by = match_by;
            _plan = plan;
        }
    }

    /**
     * The import configuration dialog: a delimiter override (which re-parses), a preview, the key column + tip
     * attribute to match, a per-column include/rename panel, and a live dry-run summary. Returns the user's choices,
     * or {@code null} on cancel.
     */
    private ImportChoice showImportChoice(final Phylogeny phy, final String text) {
        final javax.swing.JDialog dialog = new javax.swing.JDialog(SwingUtilities.getWindowAncestor(this),
                "Import Metadata", java.awt.Dialog.ModalityType.APPLICATION_MODAL);
        dialog.setDefaultCloseOperation(javax.swing.WindowConstants.DISPOSE_ON_CLOSE); // 'X' disposes (not just hides)
        final ImportChoice[] result = { null };
        final NodeDataImporter.Table[] cur_table = { null };
        final int[] key_col = { 0 };
        final NodeDataImporter.MatchBy[] match_by = { NodeDataImporter.MatchBy.TIP_NAME };
        final List<JCheckBox> includes = new ArrayList<>();
        final List<JTextField> renames = new ArrayList<>();

        final JComboBox<String> delim_combo = new JComboBox<>(new String[] { "Auto", "Comma", "Tab" });
        final JPanel content = new JPanel(new java.awt.BorderLayout());

        final Runnable rebuild = () -> {
            content.removeAll();
            includes.clear();
            renames.clear();
            final Character forced = (delim_combo.getSelectedIndex() == 1) ? Character.valueOf(',')
                    : ((delim_combo.getSelectedIndex() == 2) ? Character.valueOf('\t') : null);
            final NodeDataImporter.Table table;
            try {
                table = NodeDataImporter.parseTable(text, forced);
            }
            catch (final IllegalArgumentException ex) {
                cur_table[0] = null;
                content.add(new JLabel("Cannot parse with this delimiter: " + ex.getMessage()),
                        java.awt.BorderLayout.NORTH);
                content.revalidate();
                content.repaint();
                return;
            }
            cur_table[0] = table;
            key_col[0] = table.defaultKeyColumn();
            final String[] headers = table.getHeaders();
            final int rows_shown = Math.min(8, table.getRowCount());
            final String[][] preview_data = new String[rows_shown][headers.length];
            for (int r = 0; r < rows_shown; r++) {
                for (int c = 0; c < headers.length; c++) {
                    preview_data[r][c] = table.getCell(r, c);
                }
            }
            final JTable preview = new JTable(preview_data, headers) {
                @Override
                public boolean isCellEditable(final int r, final int c) {
                    return false;
                }
            };
            preview.setAutoResizeMode(JTable.AUTO_RESIZE_OFF);
            final JScrollPane preview_scroll = new JScrollPane(preview);
            preview_scroll.setPreferredSize(new Dimension(580, 130));
            final JComboBox<String> key_combo = new JComboBox<>(headers);
            key_combo.setSelectedIndex(key_col[0]);
            final JComboBox<NodeDataImporter.MatchBy> match_combo = new JComboBox<>(NodeDataImporter.userMatchOptions());
            match_combo.setSelectedItem(match_by[0]); // preserve the user's match attribute across a delimiter re-parse
            final JLabel summary = new JLabel();
            // one row per column: [include?] header -> [rename field]; the key column's row is disabled
            final JPanel map = new JPanel(new GridLayout(0, 1, 0, 2));
            for (int c = 0; c < headers.length; c++) {
                final JCheckBox cb = new JCheckBox("", true);
                final JTextField tf = new JTextField(headers[c], 14);
                includes.add(cb);
                renames.add(tf);
                final JPanel row = new JPanel(new java.awt.FlowLayout(java.awt.FlowLayout.LEFT, 4, 0));
                row.add(cb);
                row.add(new JLabel(headers[c] + "  →"));
                row.add(tf);
                map.add(row);
            }
            final JScrollPane map_scroll = new JScrollPane(map);
            map_scroll.setPreferredSize(new Dimension(580, 120));
            final Runnable refresh = () -> summary.setText(NodeDataImporter
                    .dryRun(phy, table, key_col[0], match_by[0], planFromRows(table, key_col[0], includes, renames))
                    .summaryLine());
            final Runnable sync_key_row = () -> {
                for (int c = 0; c < headers.length; c++) {
                    includes.get(c).setEnabled(c != key_col[0]);
                    renames.get(c).setEnabled(c != key_col[0]);
                }
            };
            key_combo.addActionListener(e -> {
                key_col[0] = key_combo.getSelectedIndex();
                sync_key_row.run();
                refresh.run();
            });
            match_combo.addActionListener(e -> {
                match_by[0] = (NodeDataImporter.MatchBy) match_combo.getSelectedItem();
                refresh.run();
            });
            for (final JCheckBox cb : includes) {
                cb.addActionListener(e -> refresh.run());
            }
            sync_key_row.run();
            refresh.run();
            final JPanel controls = new JPanel(new java.awt.FlowLayout(java.awt.FlowLayout.LEFT, 4, 0));
            controls.add(new JLabel("Match table column:"));
            controls.add(key_combo);
            controls.add(new JLabel("against tip:"));
            controls.add(match_combo);
            final JPanel body = new JPanel();
            body.setLayout(new BoxLayout(body, BoxLayout.Y_AXIS));
            addLeft(body, new JLabel("Preview (first " + rows_shown + " of " + table.getRowCount() + " rows):"));
            addLeft(body, preview_scroll);
            addLeft(body, controls);
            addLeft(body, new JLabel("Columns to import (uncheck to skip; edit a name to rename its metadata field):"));
            addLeft(body, map_scroll);
            addLeft(body, summary);
            content.add(body, java.awt.BorderLayout.CENTER);
            content.revalidate();
            content.repaint();
            dialog.pack();
        };
        delim_combo.addActionListener(e -> rebuild.run());
        rebuild.run();

        final JButton ok = new JButton("Import");
        final JButton cancel = new JButton("Cancel");
        ok.addActionListener(e -> {
            final NodeDataImporter.Table table = cur_table[0];
            if (table != null) {
                result[0] = new ImportChoice(table, key_col[0], match_by[0],
                        planFromRows(table, key_col[0], includes, renames));
            }
            dialog.dispose();
        });
        cancel.addActionListener(e -> dialog.dispose());

        final JPanel top = new JPanel(new java.awt.FlowLayout(java.awt.FlowLayout.LEFT, 4, 0));
        top.add(new JLabel("Delimiter:"));
        top.add(delim_combo);
        final JPanel buttons = new JPanel();
        buttons.add(ok);
        buttons.add(cancel);
        dialog.getContentPane().setLayout(new java.awt.BorderLayout(8, 8));
        dialog.getContentPane().add(top, java.awt.BorderLayout.NORTH);
        dialog.getContentPane().add(content, java.awt.BorderLayout.CENTER);
        dialog.getContentPane().add(buttons, java.awt.BorderLayout.SOUTH);
        dialog.pack();
        dialog.setLocationRelativeTo(this);
        dialog.setVisible(true); // modal: blocks until OK/Cancel
        return result[0];
    }

    /** Build a ColumnPlan from the dialog's per-column checkbox/rename rows (extracts the UI state, then delegates
     *  to the pure {@link #buildColumnPlan}). One source of truth so the live dry-run preview and the committed
     *  import can never disagree. */
    private static NodeDataImporter.ColumnPlan planFromRows(final NodeDataImporter.Table table, final int key_col,
            final List<JCheckBox> includes, final List<JTextField> renames) {
        final boolean[] included = new boolean[table.getColumnCount()];
        final String[] headers = new String[table.getColumnCount()];
        for (int c = 0; c < table.getColumnCount(); c++) {
            included[c] = includes.get(c).isSelected();
            headers[c] = renames.get(c).getText();
        }
        return buildColumnPlan(table, key_col, included, headers);
    }

    /** Pure (testable) ColumnPlan assembly: the key column and any unchecked column are excluded from the import;
     *  each column's effective header is its (possibly renamed) text. */
    static NodeDataImporter.ColumnPlan buildColumnPlan(final NodeDataImporter.Table table, final int key_col,
            final boolean[] included, final String[] headers) {
        final NodeDataImporter.ColumnPlan plan = NodeDataImporter.ColumnPlan.importAll(table);
        for (int c = 0; c < table.getColumnCount(); c++) {
            plan.setIncluded(c, (c != key_col) && included[c]);
            plan.setHeader(c, headers[c]);
        }
        return plan;
    }

    private static void addLeft(final JPanel box, final Component c) {
        ((javax.swing.JComponent) c).setAlignmentX(Component.LEFT_ALIGNMENT);
        box.add(c);
    }

    /**
     * UI-free apply + refresh (so it is unit-testable without the modal chooser): applies the table under the given
     * column plan, and -- only when it actually annotated something -- checkpoints undo, appends a provenance
     * sentence, re-lays-out the tree, and refreshes the Color-by / Size-by dropdowns so the columns are usable.
     */
    NodeDataImporter.ImportResult importAnnotationsAndRefit(final Phylogeny phy, final NodeDataImporter.Table table,
            final int key_col, final NodeDataImporter.MatchBy match_by, final NodeDataImporter.ColumnPlan plan,
            final String source_name) {
        final TreePanel tp = getCurrentTreePanel();
        final Phylogeny before = (tp != null) ? phy.copy() : null;
        final boolean was_edited = (tp != null) && tp.isEdited();
        final int total_tips = phy.getNumberOfExternalNodes();
        final NodeDataImporter.ImportResult result = NodeDataImporter.apply(phy, table, key_col, match_by, plan);
        if ((result.getTipsAnnotated() > 0) && (tp != null)) {
            tp.pushUndoSnapshot(before, was_edited, "Import Metadata"); // now we know it changed the tree
            final String prov = importProvenance(result.getPropertyColumns(), result.getTipsAnnotated(), total_tips,
                    source_name, match_by);
            final String existing = phy.getDescription();
            phy.setDescription(ForesterUtil.isEmpty(existing) ? prov : existing + " " + prov);
            tp.setTree(phy); // recompute the layout so the new labels/data show
            tp.getControlPanel().populateColorByPropertyBox(); // surface any imported columns in "Color by:"
            tp.getControlPanel().populateSizeByPropertyBox(); // and any numeric ones in "Size by:"
            tp.getControlPanel().populateAncestralPieBox(); // and any discrete-trait ones in "Ancestral pie:"
            tp.getControlPanel().rebuildSearchFields(true); // and as searchable fields (forced: same tree, new data)
            if (TipImages.hasTipImages(phy)) {
                tp.getOptions().setShowTipImages(true); // an imported image-path column -> show the tip images at once
            }
            showWhole();
            tp.setEdited(true);
        }
        return result;
    }

    /** Pure provenance sentence appended to the tree description on an annotation import (per the repo rule). */
    static String importProvenance(final List<String> property_columns, final int tips_annotated,
            final int total_tips, final String source_name, final NodeDataImporter.MatchBy match_by) {
        final StringBuilder sb = new StringBuilder();
        sb.append("Imported metadata from table \"").append(source_name).append("\" onto ").append(tips_annotated)
          .append(" of ").append(total_tips).append(total_tips == 1 ? " tip" : " tips").append(" (matched by ")
          .append(match_by.toString().toLowerCase()).append(").");
        if (!property_columns.isEmpty()) {
            sb.append(" Columns: ").append(String.join(", ", property_columns)).append(".");
        }
        return sb.toString();
    }

    /**
     * File -> Load Alignment (FASTA): read an aligned FASTA and write each sequence onto the tip whose name matches
     * its header, as an aligned molecular sequence -- so the alignment shows beside the tree, becomes searchable, and
     * round-trips to phyloXML. Undoable (it edits the tree data). The alignment display is auto-enabled.
     */
    void loadAlignmentFasta() {
        final Phylogeny phy = currentPhylogenyForExport();
        if (phy == null) {
            return;
        }
        final JFileChooser fc = new JFileChooser();
        fc.setMultiSelectionEnabled(false);
        fc.setDialogTitle("Load Sequence Alignment (aligned FASTA)");
        fc.setFileFilter(new FileNameExtensionFilter("Aligned FASTA (*.fasta, *.fa, *.fna, *.aln, *.afa, *.fas)",
                "fasta", "fa", "fna", "aln", "afa", "fas"));
        if (getCurrentDir(DirectoryPreferences.Category.OPEN) != null) {
            fc.setCurrentDirectory(getCurrentDir(DirectoryPreferences.Category.OPEN));
        }
        if (fc.showOpenDialog(this) != JFileChooser.APPROVE_OPTION) {
            return;
        }
        final File file = fc.getSelectedFile();
        if (file == null) {
            return;
        }
        setCurrentDir(DirectoryPreferences.Category.OPEN, fc.getCurrentDirectory());
        final org.forester.msa.Msa msa;
        try {
            msa = org.forester.io.parsers.FastaParser.parseMsa(file);
        }
        catch (final IOException e) {
            JOptionPane.showMessageDialog(this,
                    "Could not read an alignment from \"" + file.getName() + "\":\n" + e.getMessage()
                            + "\n\n(The file must be an aligned FASTA -- all sequences the same length.)",
                    "Alignment Load Failed", JOptionPane.ERROR_MESSAGE);
            return;
        }
        if ((msa == null) || (msa.getNumberOfSequences() < 1)) {
            JOptionPane.showMessageDialog(this, "No sequences found in \"" + file.getName() + "\".",
                    "Alignment Load Failed", JOptionPane.ERROR_MESSAGE);
            return;
        }
        final AlignmentImporter.Result result = applyAlignmentAndRefit(phy, msa, file.getName());
        if (result.getTipsAligned() == 0) {
            JOptionPane.showMessageDialog(this,
                    "None of the " + msa.getNumberOfSequences() + " alignment sequences matched a tip name.",
                    "No Tips Matched", JOptionPane.WARNING_MESSAGE);
        }
        else {
            final boolean warn = (result.getUnmatchedRows() > 0) || (result.getTipsWithoutSequence() > 0);
            JOptionPane.showMessageDialog(this, result.summary(), "Alignment Loaded",
                    warn ? JOptionPane.WARNING_MESSAGE : JOptionPane.INFORMATION_MESSAGE);
        }
    }

    /** Dialog-free core of {@link #loadAlignmentFasta}: undo snapshot + provenance + write the alignment onto the tips +
     *  auto-enable the display + refit. Testable. Mirrors {@link #importAnnotationsAndRefit}. */
    AlignmentImporter.Result applyAlignmentAndRefit(final Phylogeny phy, final org.forester.msa.Msa msa,
            final String source_name) {
        final TreePanel tp = getCurrentTreePanel();
        final Phylogeny before = (tp != null) ? phy.copy() : null;
        final boolean was_edited = (tp != null) && tp.isEdited();
        final int total_tips = phy.getNumberOfExternalNodes();
        final AlignmentImporter.Result result = AlignmentImporter.apply(phy, msa);
        if ((result.getTipsAligned() > 0) && (tp != null)) {
            tp.pushUndoSnapshot(before, was_edited, "Load Alignment"); // now we know it changed the tree
            final String prov = "Loaded a sequence alignment from \"" + source_name + "\" ("
                    + result.getAlignmentLength() + " columns) onto " + result.getTipsAligned() + " of " + total_tips
                    + (total_tips == 1 ? " tip." : " tips.");
            final String existing = phy.getDescription();
            phy.setDescription(ForesterUtil.isEmpty(existing) ? prov : existing + " " + prov);
            tp.setTree(phy); // recompute the layout so the alignment track shows
            tp.getControlPanel().rebuildSearchFields(true); // the molecular sequence becomes searchable
            // The tips carry an alignment only NOW, so the "Sequence Alignment" checkbox has to become available:
            // force the rescan, because the presence scan is cached by tree IDENTITY and the import mutated this
            // same tree in place (a cache keyed on the shape of its input is stale when the VALUES change).
            tp.getControlPanel().updateDataCheckboxVisibility(true);
            tp.getControlPanel().setCheckbox(DisplayOption.SHOW_MSA, true); // show the alignment at once
            showWhole();
            tp.setEdited(true);
        }
        return result;
    }

    /**
     * File -> Import GTDB Taxonomy: read a GTDB-Tk-style table (a tip-key column + a GTDB classification column
     * {@code d__…;…;s__…}) and write the genome-based taxonomy onto the matching tips -- each rank as a
     * {@code gtdb:<rank>} property + a taxonomy at the most specific rank -- so GTDB (the bacterial/archaeal standard)
     * drives Color-by / Annotation Fields / search entirely offline. Undoable.
     */
    void importGtdbTaxonomy() {
        final Phylogeny phy = currentPhylogenyForExport();
        if (phy == null) {
            return;
        }
        final JFileChooser fc = new JFileChooser();
        fc.setMultiSelectionEnabled(false);
        fc.setDialogTitle("Import GTDB Taxonomy (GTDB-Tk table)");
        fc.setFileFilter(new FileNameExtensionFilter("GTDB-Tk / GTDB tables (*.tsv, *.csv, *.txt)", "tsv", "csv", "txt"));
        if (getCurrentDir(DirectoryPreferences.Category.OPEN) != null) {
            fc.setCurrentDirectory(getCurrentDir(DirectoryPreferences.Category.OPEN));
        }
        if (fc.showOpenDialog(this) != JFileChooser.APPROVE_OPTION) {
            return;
        }
        final File file = fc.getSelectedFile();
        if (file == null) {
            return;
        }
        setCurrentDir(DirectoryPreferences.Category.OPEN, fc.getCurrentDirectory());
        final String text;
        try {
            text = Files.readString(file.toPath());
        }
        catch (final IOException e) {
            JOptionPane.showMessageDialog(this, "Failed to read " + file + ":\n" + e.getMessage(), "Read Failed",
                    JOptionPane.ERROR_MESSAGE);
            return;
        }
        final int annotated = importGtdbAndRefit(phy, text, file.getName());
        if (annotated < 0) {
            JOptionPane.showMessageDialog(this,
                    "Could not read a GTDB classification from \"" + file.getName() + "\".\n"
                            + "Expected a table (TSV/CSV) with a tip-name column and a GTDB classification column "
                            + "(values like d__Bacteria;p__…;s__…), e.g. a GTDB-Tk summary.",
                    "Import GTDB Taxonomy", JOptionPane.WARNING_MESSAGE);
        }
        else if (annotated == 0) {
            JOptionPane.showMessageDialog(this,
                    "No tips matched the table's key column by name — nothing was imported.\n"
                            + "The classification column was found, but no tip name equalled a row's key.",
                    "Import GTDB Taxonomy", JOptionPane.WARNING_MESSAGE);
        }
        else {
            JOptionPane.showMessageDialog(this,
                    "Imported GTDB taxonomy onto " + annotated + " of " + phy.getNumberOfExternalNodes()
                            + " tips.\nColor by (or add a Metadata Column for) gtdb:phylum / gtdb:family / gtdb:genus …",
                    "Import GTDB Taxonomy", JOptionPane.INFORMATION_MESSAGE);
        }
    }

    /**
     * Dialog-free testable core of {@link #importGtdbTaxonomy()}: parse the table, find the GTDB classification column
     * (values look like {@code d__…}) and the key column (a genome-id / node_id / name column, else the first
     * non-classification column -- see {@link #gtdbKeyColumn}), apply the classifications to tips matched BY NAME, and
     * -- only when it changed the tree -- checkpoint undo, append a provenance sentence, re-lay-out, and refresh the
     * Color-by / search inputs. Returns the number of tips annotated, or -1 on a parse error / no GTDB classification
     * column.
     */
    int importGtdbAndRefit(final Phylogeny phy, final String text, final String source_name) {
        final NodeDataImporter.Table table;
        try {
            table = NodeDataImporter.parseTable(text);
        }
        catch (final Exception e) {
            return -1;
        }
        final int class_col = gtdbClassificationColumn(table);
        if (class_col < 0) {
            return -1;
        }
        final int key_col = gtdbKeyColumn(table, class_col);
        final java.util.Map<String, String> map = new java.util.HashMap<String, String>();
        for (int r = 0; r < table.getRowCount(); ++r) {
            final String k = table.getCell(r, key_col);
            final String c = table.getCell(r, class_col);
            if ((k != null) && (k.trim().length() > 0) && (c != null)) {
                map.put(k.trim(), c);
            }
        }
        final TreePanel tp = getCurrentTreePanel();
        final Phylogeny before = (tp != null) ? phy.copy() : null;
        final boolean was_edited = (tp != null) && tp.isEdited();
        final int total_tips = phy.getNumberOfExternalNodes();
        final int annotated;
        try {
            annotated = org.forester.archaeopteryx.tools.GtdbTaxonomy.applyByTipName(phy, map);
        }
        catch (final Exception e) {
            return -1;
        }
        if ((annotated > 0) && (tp != null)) {
            tp.pushUndoSnapshot(before, was_edited, "Import GTDB Taxonomy");
            final String prov = "Imported GTDB taxonomy from table \"" + source_name + "\" onto " + annotated + " of "
                    + total_tips + (total_tips == 1 ? " tip" : " tips") + " (gtdb:domain … gtdb:species).";
            final String existing = phy.getDescription();
            phy.setDescription(ForesterUtil.isEmpty(existing) ? prov : existing + " " + prov);
            tp.setTree(phy);
            tp.getControlPanel().populateColorByPropertyBox(); // surface the gtdb:* ranks in "Color by:"
            tp.getControlPanel().populateSizeByPropertyBox(); // (consistency with the annotation-import refresh path)
            tp.getControlPanel().populateAncestralPieBox();
            tp.getControlPanel().rebuildSearchFields(true); // and as searchable fields (forced: same tree, new data)
            showWhole();
            tp.setEdited(true);
        }
        return annotated;
    }

    /** The first table column whose values look like a GTDB classification string ({@code d__…;p__…;s__…}); -1 if
     *  none. Package-visible for {@link ImportGtdbToolTest}. */
    static int gtdbClassificationColumn(final NodeDataImporter.Table table) {
        for (int c = 0; c < table.getColumnCount(); ++c) {
            for (int r = 0; r < table.getRowCount(); ++r) {
                if (org.forester.archaeopteryx.tools.GtdbTaxonomy.looksLikeGtdb(table.getCell(r, c))) {
                    return c;
                }
            }
        }
        return -1;
    }

    /**
     * The column to key the join on (matched against tip names), given the detected {@code class_col}. Prefers a GTDB-Tk
     * genome-id header (user_genome / genome / accession / bin_id / bin), else the table's node_id/name key column, else
     * the first column that is not the classification -- so an unrelated "name" column can't hijack the key on a
     * GTDB-Tk table that also carries one. Package-visible for {@link ImportGtdbToolTest}.
     */
    static int gtdbKeyColumn(final NodeDataImporter.Table table, final int class_col) {
        final String[] headers = table.getHeaders();
        for (int c = 0; c < headers.length; ++c) {
            if (c == class_col) {
                continue;
            }
            final String h = (headers[c] == null) ? "" : headers[c].trim().toLowerCase(java.util.Locale.ROOT);
            if (h.equals("user_genome") || h.equals("genome") || h.equals("accession") || h.equals("bin_id")
                    || h.equals("bin")) {
                return c;
            }
        }
        final int def = table.defaultKeyColumn(); // a node_id/name column if the table has one (else 0)
        if ((def >= 0) && (def != class_col)) {
            return def;
        }
        for (int c = 0; c < table.getColumnCount(); ++c) {
            if (c != class_col) {
                return c;
            }
        }
        return class_col; // single-column table (degenerate; applyByTipName then matches the classification as a name)
    }

    /**
     * A chosen export scope: the tips to export, a human phrase for the completion message, and whether the
     * scope is a restricted subset of the whole loaded tree (sub-tree display or a selection) -- in which case
     * the suggested file name gets a {@code _N} element-count suffix.
     */
    private static final class ExportScope {
        final List<PhylogenyNode> tips;
        final String              description;
        final boolean             restricted;

        ExportScope(final List<PhylogenyNode> tips, final String description, final boolean restricted) {
            this.tips = tips;
            this.description = description;
            this.restricted = restricted;
        }
    }

    /**
     * Decide which tips a data export covers. The scope is the selected EXTERNAL tips (branch-click a clade to
     * select its tips; a selected internal node contributes nothing). With no tips selected the whole displayed
     * (sub)tree is used silently; otherwise the user picks Selected / Not-selected / All displayed / Cancel.
     * Returns null only if the user cancelled.
     */
    private ExportScope chooseExportTips(final Phylogeny phy) {
        final List<PhylogenyNode> all = phy.getExternalNodes();
        final TreePanel tp = _mainpanel.getCurrentTreePanel();
        final boolean from_subtree = (tp != null) && tp.isCurrentTreeIsSubtree();
        final int[] shown = (tp != null) ? tp.tipFilterCounts() : null; // Show Only Matches: the table of the tips shown
        final String all_desc = all.size() + " external nodes"
                + (from_subtree ? " in the currently displayed subtree" : "")
                + ((shown != null) ? " (the tips shown, of " + shown[1] + ")" : "");
        final boolean not_all = from_subtree || (shown != null); // the file's name then says how many
        final List<PhylogenyNode> selected = (tp == null) ? new ArrayList<>()
                : NodeDataExporter.selectedExternalTips(phy, tp.getFoundNodesAsListOfPhylogenyNodes());
        if (selected.isEmpty()) {
            // no selection -> whole displayed tree, no prompt; restricted only if that tree is a sub-tree
            return new ExportScope(all, all_desc, not_all);
        }
        final List<PhylogenyNode> not_selected = NodeDataExporter.complementExternalTips(all, selected);
        final Object[] options = {"Selected tips (" + selected.size() + ")",
                "Not-selected tips (" + not_selected.size() + ")", "All displayed tips (" + all.size() + ")",
                "Cancel"};
        // FlatLaf/macOS lays option-dialog buttons right-to-left (default on the right). For this multi-choice
        // picker a left-to-right reading order (Selected, Not-selected, All, Cancel) is clearer, so force
        // forward button order for just this dialog and restore the previous setting afterwards.
        final Object prev_yes_last = UIManager.get("OptionPane.isYesLast");
        if (!_embedded) { // JVM-wide: a host dialog opened meanwhile would see it
            UIManager.put("OptionPane.isYesLast", Boolean.FALSE);
        }
        final int choice;
        try {
            choice = JOptionPane.showOptionDialog(this,
                    selected.size() + " of " + all.size() + " tips are selected. Which tips do you want to export?",
                    "Export Scope", JOptionPane.DEFAULT_OPTION, JOptionPane.QUESTION_MESSAGE, null, options,
                    options[0]);
        }
        finally {
            if (!_embedded) {
                UIManager.put("OptionPane.isYesLast", prev_yes_last);
            }
        }
        switch (choice) {
            case 0:
                return new ExportScope(selected, selected.size() + " selected tips", true);
            case 1:
                return new ExportScope(not_selected, not_selected.size() + " not-selected tips", true);
            case 2:
                return new ExportScope(all, all_desc, not_all);
            default:
                return null; // Cancel or dialog closed
        }
    }

    private Phylogeny currentPhylogenyForExport() {
        if (_mainpanel.getCurrentTreePanel() == null) {
            return null;
        }
        final Phylogeny phy = _mainpanel.getCurrentPhylogeny();
        return ((phy == null) || phy.isEmpty()) ? null : phy;
    }

    /** A suggested file name for a data export: the loaded tree file's base name (or the tree name) + ext. */
    private String suggestedExportName(final Phylogeny phy, final String ext, final int count) {
        String base = null;
        if ((_mainpanel.getCurrentTreePanel() != null) && (_mainpanel.getCurrentTreePanel().getTreeFile() != null)) {
            base = _mainpanel.getCurrentTreePanel().getTreeFile().getName();
            final int dot = base.lastIndexOf('.');
            if (dot > 0) {
                base = base.substring(0, dot);
            }
        }
        if (ForesterUtil.isEmpty(base)) {
            base = ForesterUtil.isEmpty(phy.getName()) ? "tree_data" : phy.getName();
        }
        // A restricted export (count >= 0) tags the name with how many elements it holds, e.g. flavi_43.tsv.
        final String suffix = (count >= 0) ? ("_" + count) : "";
        return base.replaceAll("[^A-Za-z0-9._-]+", "_") + suffix + ext;
    }

    /** Shared save flow for the read-only data exports: pick a file (overwrite-confirmed) and write the text. */
    private void writeDataExportToFile(final String content, final String what, final int count,
                                       final String scope_desc, final String suggested_name, final String note) {
        if (ForesterUtil.isEmpty(content)) {
            JOptionPane.showMessageDialog(this, "There is no " + what + " in this tree to export.",
                    "Nothing to Export", JOptionPane.INFORMATION_MESSAGE);
            return;
        }
        final JFileChooser fc = new JFileChooser();
        fc.setMultiSelectionEnabled(false);
        if (getCurrentDir(DirectoryPreferences.Category.EXPORT) != null) {
            fc.setCurrentDirectory(getCurrentDir(DirectoryPreferences.Category.EXPORT));
        }
        if (!ForesterUtil.isEmpty(suggested_name)) {
            fc.setSelectedFile(new File(suggested_name));
        }
        if (fc.showSaveDialog(this) != JFileChooser.APPROVE_OPTION) {
            return;
        }
        final File file = fc.getSelectedFile();
        if (file == null) {
            return;
        }
        if (file.exists() && (JOptionPane.showConfirmDialog(this, file + " already exists.\nOverwrite?",
                "Overwrite?", JOptionPane.OK_CANCEL_OPTION, JOptionPane.QUESTION_MESSAGE) != JOptionPane.OK_OPTION)) {
            return;
        }
        try (final Writer w = new BufferedWriter(new FileWriter(file))) {
            w.write(content);
        }
        catch (final IOException e) {
            JOptionPane.showMessageDialog(this, "Failed to write " + file + ":\n" + e.getMessage(),
                    "Write Failed", JOptionPane.ERROR_MESSAGE);
            return;
        }
        setCurrentDir(DirectoryPreferences.Category.EXPORT, fc.getCurrentDirectory());
        final String msg = "Wrote " + count + " " + what + " from " + scope_desc + " to:\n" + file
                + (ForesterUtil.isEmpty(note) ? "" : "\n\n" + note);
        JOptionPane.showMessageDialog(this, msg, "Export Complete", JOptionPane.INFORMATION_MESSAGE);
    }

    static File writeToFile(final Phylogeny t,
                            final MainPanel mp,
                            final JFileChooser save_filechooser,
                            final File current_dir,
                            final Container contentpane,
                            final Component comp) {
        File new_file = null;
        if (t == null) {
            return null;
        }
        String initial_filename = null;
        if (mp.getCurrentTreePanel().getTreeFile() != null) {
            try {
                initial_filename = mp.getCurrentTreePanel().getTreeFile().getCanonicalPath();
            } catch (final IOException e) {
                initial_filename = null;
            }
        }
        if (!ForesterUtil.isEmpty(initial_filename)) {
            save_filechooser.setSelectedFile(new File(initial_filename));
        } else {
            save_filechooser.setSelectedFile(new File(""));
        }
        final File my_dir = current_dir;
        if (my_dir != null) {
            save_filechooser.setCurrentDirectory(my_dir);
        }
        final int result = save_filechooser.showSaveDialog(contentpane);
        final File file = save_filechooser.getSelectedFile();
        new_file = save_filechooser.getCurrentDirectory();
        boolean exception = false;
        if ((file != null) && (result == JFileChooser.APPROVE_OPTION)) {
            if (file.exists()) {
                final int i = JOptionPane.showConfirmDialog(comp,
                        file + " already exists.\nOverwrite?",
                        "Overwrite?",
                        JOptionPane.OK_CANCEL_OPTION,
                        JOptionPane.QUESTION_MESSAGE);
                if (i != JOptionPane.OK_OPTION) {
                    return null;
                } else {
                    final File to = new File(file.getAbsoluteFile().toString() + AptxConstants.BACKUP_FILE_SUFFIX);
                    try {
                        ForesterUtil.copyFile(file, to);
                    } catch (final Exception e) {
                        JOptionPane.showMessageDialog(comp,
                                "Failed to create backup copy " + to,
                                "Failed to Create Backup Copy",
                                JOptionPane.WARNING_MESSAGE);
                    }
                    try {
                        file.delete();
                    } catch (final Exception e) {
                        JOptionPane.showMessageDialog(comp,
                                "Failed to delete: " + file,
                                "Failed to Delete",
                                JOptionPane.WARNING_MESSAGE);
                    }
                }
            }
            if (save_filechooser.getFileFilter() == MainFrame.nhfilter) {
                exception = writeAsNewHampshire(mp.getCurrentTreePanel(), mp.getOptions(), exception, file);
            } else if (save_filechooser.getFileFilter() == MainFrame.xmlfilter) {
                exception = writeAsPhyloXml(mp.getCurrentTreePanel(), mp.getOptions(), exception, file);
            } else if (save_filechooser.getFileFilter() == MainFrame.nexusfilter) {
                exception = writeAsNexus(mp.getCurrentTreePanel(), mp.getOptions(), exception, file);
            }
            // "*.*":
            else {
                final String file_name = file.getName().trim().toLowerCase();
                if (file_name.endsWith(".nh") || file_name.endsWith(".newick") || file_name.endsWith(".phy")
                        || file_name.endsWith(".tree")) {
                    exception = writeAsNewHampshire(mp.getCurrentTreePanel(), mp.getOptions(), exception, file);
                } else if (file_name.endsWith(".nex") || file_name.endsWith(".nexus")) {
                    exception = writeAsNexus(mp.getCurrentTreePanel(), mp.getOptions(), exception, file);
                }
                // XML is default:
                else {
                    exception = writeAsPhyloXml(mp.getCurrentTreePanel(), mp.getOptions(), exception, file);
                }
            }
            if (!exception) {
                mp.setTitleOfSelectedTab(file.getName());
                mp.getCurrentTreePanel().setTreeFile(file);
                mp.getCurrentTreePanel().setEdited(false);
            }
        }
        return new_file;
    }

    static File writeToGraphicsFile(final Phylogeny t,
                                    final GraphicsExportType type,
                                    final MainPanel mp,
                                    final JFileChooser writetographics_filechooser,
                                    final Component component,
                                    final Container contentpane,
                                    final File current_dir) {
        File new_dir = null;
        if ((t == null) || t.isEmpty()) {
            return null;
        }
        String initial_filename = "";
        if (mp.getCurrentTreePanel().getTreeFile() != null) {
            initial_filename = mp.getCurrentTreePanel().getTreeFile().toString();
        }
        if (initial_filename.indexOf('.') > 0) {
            initial_filename = initial_filename.substring(0, initial_filename.lastIndexOf('.'));
        }
        initial_filename = initial_filename + "." + type;
        writetographics_filechooser.setSelectedFile(new File(initial_filename));
        final File my_dir = current_dir;
        if (my_dir != null) {
            writetographics_filechooser.setCurrentDirectory(my_dir);
        }
        final int result = writetographics_filechooser.showSaveDialog(contentpane);
        File file = writetographics_filechooser.getSelectedFile();
        //setCurrentDir( writetographics_filechooser.getCurrentDirectory() );
        new_dir = writetographics_filechooser.getCurrentDirectory();
        if ((file != null) && (result == JFileChooser.APPROVE_OPTION)) {
            if (!file.toString().toLowerCase().endsWith(type.toString())) {
                file = new File(file.toString() + "." + type);
            }
            if (file.exists()) {
                final int i = JOptionPane.showConfirmDialog(component,
                        file + " already exists. Overwrite?",
                        "Warning",
                        JOptionPane.OK_CANCEL_OPTION,
                        JOptionPane.WARNING_MESSAGE);
                if (i != JOptionPane.OK_OPTION) {
                    return null;
                } else {
                    try {
                        file.delete();
                    } catch (final Exception e) {
                        JOptionPane.showMessageDialog(component,
                                "Failed to delete: " + file,
                                "Error",
                                JOptionPane.WARNING_MESSAGE);
                    }
                }
            }
            writePhylogenyToGraphicsFile(file.toString(), type, mp, component, contentpane);
        }
        return new_dir;
    }

    static File writeToPdf(final Phylogeny t,
                           final MainPanel mp,
                           final JFileChooser writetopdf_filechooser,
                           final File curr_dir,
                           final Container contentpane,
                           final Component component) {
        if ((t == null) || t.isEmpty()) {
            return null;
        }
        String initial_filename = "";
        if (mp.getCurrentTreePanel().getTreeFile() != null) {
            initial_filename = mp.getCurrentTreePanel().getTreeFile().toString();
        }
        if (initial_filename.indexOf('.') > 0) {
            initial_filename = initial_filename.substring(0, initial_filename.lastIndexOf('.'));
        }
        initial_filename = initial_filename + ".pdf";
        writetopdf_filechooser.setSelectedFile(new File(initial_filename));
        final File my_dir = curr_dir;
        if (my_dir != null) {
            writetopdf_filechooser.setCurrentDirectory(my_dir);
        }
        final int result = writetopdf_filechooser.showSaveDialog(contentpane);
        File file = writetopdf_filechooser.getSelectedFile();
        // setCurrentDir( writetopdf_filechooser.getCurrentDirectory() );
        final File new_current_dir = writetopdf_filechooser.getCurrentDirectory();
        if ((file != null) && (result == JFileChooser.APPROVE_OPTION)) {
            if (!file.toString().toLowerCase().endsWith(".pdf")) {
                file = new File(file.toString() + ".pdf");
            }
            if (file.exists()) {
                final int i = JOptionPane.showConfirmDialog(component,
                        file + " already exists. Overwrite?",
                        "WARNING",
                        JOptionPane.OK_CANCEL_OPTION,
                        JOptionPane.WARNING_MESSAGE);
                if (i != JOptionPane.OK_OPTION) {
                    return null;
                }
            }
            exportPhylogenyToPdf(file.toString(), mp.getOptions(), mp.getCurrentTreePanel(), component);
        }
        return new_current_dir;
    }
}

class DefaultFilter extends FileFilter {

    @Override
    public boolean accept(final File f) {
        final String file_name = f.getName().trim().toLowerCase();
        return file_name.endsWith(".nh") || file_name.endsWith(".newick") || file_name.endsWith(".phy")
                || file_name.endsWith(".nwk") || file_name.endsWith(".phb") || file_name.endsWith(".ph")
                || file_name.endsWith(".tr") || file_name.endsWith(".dnd") || file_name.endsWith(".tree")
                || file_name.endsWith(".nhx") || file_name.endsWith(".xml") || file_name.endsWith(".phyloxml")
                || file_name.endsWith("phylo.xml") || file_name.endsWith(".pxml") || file_name.endsWith(".nexus")
                || file_name.endsWith(".nx") || file_name.endsWith(".nex") || file_name.endsWith(".tre")
                || file_name.endsWith(".zip") || file_name.endsWith(".tol") || file_name.endsWith(".tolxml")
                || file_name.endsWith(".con") || file_name.endsWith(".json") || file_name.endsWith(".nxs")
                || file_name.endsWith(".trees") || f.isDirectory();
    }

    @Override
    public String getDescription() {
        return "All supported files (*.xml, *.phyloxml, *phylo.xml, *.nhx, *.nh, *.newick, *.nex, *.nexus, *.phy, *.tre, *.tree, *.tol, *.json, ...)";
    }
}

class GraphicsFileFilter extends FileFilter {

    @Override
    public boolean accept(final File f) {
        final String file_name = f.getName().trim().toLowerCase();
        return file_name.endsWith(".jpg") || file_name.endsWith(".jpeg") || file_name.endsWith(".png")
                || f.isDirectory();
    }

    @Override
    public String getDescription() {
        return "Image files (*.jpg, *.jpeg, *.png)";
    }
}

class NexusFilter extends FileFilter {

    @Override
    public boolean accept(final File f) {
        final String file_name = f.getName().trim().toLowerCase();
        return file_name.endsWith(".nex") || file_name.endsWith(".nexus") || file_name.endsWith(".nx")
                || file_name.endsWith(".tre") || file_name.endsWith(".nxs") || file_name.endsWith(".trees")
                || file_name.endsWith(".con") || f.isDirectory();
    }

    @Override
    public String getDescription() {
        return "Nexus files (*.nex, *.nexus, *.nx, *.nxs, *.tre, *.trees, *.con)";
    }
} // NexusFilter

class NHFilter extends FileFilter {

    @Override
    public boolean accept(final File f) {
        final String file_name = f.getName().trim().toLowerCase();
        return file_name.endsWith(".nh") || file_name.endsWith(".newick") || file_name.endsWith(".phy")
                || file_name.endsWith(".tr") || file_name.endsWith(".tree") || file_name.endsWith(".dnd")
                || file_name.endsWith(".ph") || file_name.endsWith(".phb") || file_name.endsWith(".nwk")
                || f.isDirectory();
    }

    @Override
    public String getDescription() {
        return "New Hampshire - Newick files (*.nh, *.newick, *.phy, *.tree, *.dnd, *.tr, *.ph, *.phb, *.nwk)";
    }
} // NHFilter

class NHXFilter extends FileFilter {

    @Override
    public boolean accept(final File f) {
        final String file_name = f.getName().trim().toLowerCase();
        return file_name.endsWith(".nhx") || f.isDirectory();
    }

    @Override
    public String getDescription() {
        return "NHX files (*.nhx) [deprecated]";
    }
}

class PdfFilter extends FileFilter {

    @Override
    public boolean accept(final File f) {
        return f.getName().trim().toLowerCase().endsWith(".pdf") || f.isDirectory();
    }

    @Override
    public String getDescription() {
        return "PDF files (*.pdf)";
    }
} // PdfFilter

class TolFilter extends FileFilter {

    @Override
    public boolean accept(final File f) {
        final String file_name = f.getName().trim().toLowerCase();
        return (file_name.endsWith(".tol") || file_name.endsWith(".tolxml") || file_name.endsWith(".zip") || f
                .isDirectory()) && (!file_name.endsWith(".xml.zip"));
    }

    @Override
    public String getDescription() {
        return "Tree of Life files (*.tol, *.tolxml)";
    }
} // TolFilter

class XMLFilter extends FileFilter {

    @Override
    public boolean accept(final File f) {
        final String file_name = f.getName().trim().toLowerCase();
        return file_name.endsWith(".xml") || file_name.endsWith(".phyloxml") || file_name.endsWith("phylo.xml")
                || file_name.endsWith(".pxml") || file_name.endsWith(".zip") || f.isDirectory();
    }

    @Override
    public String getDescription() {
        return "phyloXML files (*.xml, *.phyloxml, *phylo.xml, *.pxml, *.zip)";
    }
} // XMLFilter

class JsonFilter extends FileFilter {

    @Override
    public boolean accept(final File f) {
        // .auspice.json ends with .json, so the single check covers both
        return f.getName().trim().toLowerCase().endsWith(".json") || f.isDirectory();
    }

    @Override
    public String getDescription() {
        return "Auspice / Nextstrain JSON files (*.json, *.auspice.json)";
    }
} // JsonFilter
