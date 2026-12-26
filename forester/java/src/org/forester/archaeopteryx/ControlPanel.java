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

import java.awt.BorderLayout;
import java.awt.Color;
import java.awt.BasicStroke;
import java.awt.Component;
import java.awt.Dimension;
import java.awt.FlowLayout;
import java.awt.Font;
import java.awt.Graphics;
import java.awt.Graphics2D;
import java.awt.RenderingHints;
import java.awt.GridBagConstraints;
import java.awt.GridBagLayout;
import java.awt.GridLayout;
import java.awt.Insets;
import java.awt.Toolkit;
import java.awt.event.ActionEvent;
import java.awt.event.InputEvent;
import javax.swing.AbstractAction;
import javax.swing.KeyStroke;
import javax.swing.undo.UndoManager;
import java.awt.event.ActionListener;
import java.awt.event.KeyAdapter;
import java.awt.event.KeyEvent;
import java.util.ArrayList;
import java.util.EnumMap;
import java.util.HashMap;
import java.util.HashSet;
import java.util.List;
import java.util.Map;
import java.util.Set;

import com.formdev.flatlaf.FlatClientProperties;

import javax.swing.AbstractButton;
import javax.swing.BorderFactory;
import javax.swing.Box;
import javax.swing.ButtonGroup;
import javax.swing.DefaultListCellRenderer;
import javax.swing.Icon;
import javax.swing.JButton;
import javax.swing.JCheckBoxMenuItem;
import javax.swing.JCheckBox;
import javax.swing.JComponent;
import javax.swing.JComboBox;
import javax.swing.JLabel;
import javax.swing.JSlider;
import javax.swing.JList;
import javax.swing.JPanel;
import javax.swing.JScrollBar;
import javax.swing.JTextField;
import javax.swing.JToggleButton;

import org.forester.archaeopteryx.Options.CLADOGRAM_TYPE;
import org.forester.archaeopteryx.Options.PHYLOGENY_GRAPHICS_TYPE;
import org.forester.archaeopteryx.util.TypomaticJButton;
import org.forester.phylogeny.Phylogeny;
import org.forester.phylogeny.PhylogenyMethods;
import org.forester.phylogeny.PhylogenyMethods.DESCENDANT_SORT_PRIORITY;
import org.forester.phylogeny.PhylogenyNode;
import org.forester.phylogeny.iterators.PhylogenyNodeIterator;
import org.forester.util.ForesterUtil;

final class ControlPanel extends JPanel implements ActionListener {

    /**
     * Makes a header bold: the component's own font -- the look-and-feel's GUI font, the one every menu and
     * control shares ({@link MainFrame#applyGuiFont}; Christian, 2026-10-27) -- in its bold variant. The panel
     * sets no font of its own any more. Labels and buttons only: both carry the look-and-feel's font from
     * construction (a bare JComponent or a JPanel has none until parented).
     */
    static void bold(final JLabel label) {
        label.setFont(label.getFont().deriveFont(Font.BOLD));
    }

    static void bold(final AbstractButton button) {
        button.setFont(button.getFont().deriveFont(Font.BOLD));
    }
    // Two sub-tree navigation buttons: "R" jumps all the way back to the complete tree,
    // "R1" moves up by a single level to the immediate super-tree.
    // R / R1 / U and the two radial rotate buttons are drawn glyphs (ControlButtonIcon), not letters: the
    // letters taught nothing ("R1" least of all), and the rotate pair used to be a Unicode circular arrow with a
    // "CW"/"CCW" text fallback for fonts that could not render it -- a drawn icon has nothing to fall back from.
    // The zoom cross (Y+, X- E F W X+, Y-) holds commonly-used functions, so give those buttons a
    // taller click target than the other small control-panel buttons.
    private static final int    ZOOM_BUTTON_HEIGHT        = 24;
    // The full-width Y+/Y- buttons can be a little shorter than the cross-row buttons.
    private static final int    ZOOM_Y_BUTTON_HEIGHT      = 18;
    // Display checkboxes are packed tightly together (no extra gap between consecutive ones).
    private static final int    CHECKBOX_GAP              = 0;
    // The P/A/C row carries no letters any more, so the words live in the tooltip + accessible name.
    static final String PHYLOGRAM_TIP =
            "Phylogram: branch lengths drawn to scale, so the tips end ragged. Greyed in the circular layout, where every "
                    + "phylogram carries its labels to the outer ring instead; there the aligned phylogram is the one drawn";
    static final String ALIGNED_PHYLOGRAM_TIP =
            "Aligned phylogram: branch lengths to scale, with each tip carried on to a common tip column or, in the "
                    + "circular layout, to the outer ring. Greyed in unrooted, which has no column or ring to carry them to";
    static final String CLADOGRAM_TIP = "Cladogram: topology only; branch lengths ignored, all tips flush";
    private static final String SEARCH_TIP_TEXT = "Enter text to search for. Use ',' for logical OR and '+' for logical AND (not used in this manner for regular expression searches).";
    private static final long serialVersionUID = -8463483932821545633L;
    private JComboBox<String> _color_by_property_cb;
    private JComboBox<String> _size_by_property_cb;
    // "Ancestral pie:" -- shown adaptively (label + combo hidden together) only when the tree carries BEAST
    // discrete/geographic traits (a `beast:<trait>_set_prob` property); see populateAncestralPieBox().
    private JComboBox<String> _ancestral_pie_property_cb;
    private JLabel            _ancestral_pie_label;
    // Time | Div -- a segmented toggle sitting with the layout and P/A/C rows, because "what does the depth axis
    // MEAN" is the same question they answer, not a data choice like "Color by". Shown adaptively, only for a tree
    // that can be laid out BOTH ways (see BranchLengthLayout). A reversible display mode.
    private JToggleButton _branch_length_time_tb;
    private JToggleButton _branch_length_div_tb;
    private JPanel        _branch_lengths_panel;
    /** Opens/closes the Clock plot window; shown for a tree that has a clock plot, pressed while it is open. */
    private JToggleButton _clock_plot_tb;
    static final String   CLOCK_PLOT_TIP = "Plot each tip's date against its divergence from the root, with a "
            + "least-squares line through the tips (its slope is the rate), in a window linked to the tree";
    /** Short enough for a two-button row in a ~160px column; the tooltip carries the full meaning. */
    private static final String BRANCH_LENGTH_DIV_SHORT      = "Div";
    // TIME is the lengths the tree states in time, and the gap between its dates only where it states none (a
    // phyloXML file saved from the Div view states its divergence; a Newick or Nexus one keeps no dates and is not
    // offered the switch at all): in a summary tree the two need not agree. The tooltip says what the layout does.
    private static final String BRANCH_LENGTH_TIME_TIP       = "Lay the tree out by TIME: each branch at its "
            + "stated length in time, not recomputed from the dates. A tree saved as phyloXML while divergence was "
            + "shown states its divergence instead, and gets its lengths in time from the dates of its nodes.";
    private static final String BRANCH_LENGTH_DIV_STORED_TIP = "Lay the tree out by DIVERGENCE: genetic change "
            + "along each branch, as recorded in the file (substitutions/site)";
    private static final String BRANCH_LENGTH_DIV_DERIVED_TIP = "Lay the tree out by DIVERGENCE, DERIVED as the "
            + "branch's clock rate x its length in time (a branch that took in a deleted node keeps that node's rate "
            + "for its part). An inference from the model that produced this tree, not a value the file recorded.";
    private static final String COLOR_BY_PROPERTY_NONE = "None";
    private boolean _color_branches;
    private JCheckBox _use_visual_styles_cb;
    // The settings from the conf file
    private final Configuration _configuration;
    private JButton _decr_domain_structure_evalue_thr;
    private JToggleButton _display_as_unaligned_phylogram_rb;
    private JToggleButton _display_as_aligned_phylogram_rb;
    private JToggleButton _display_as_cladogram_rb;
    private ButtonGroup _display_as_buttongroup;
    private JButton      _theme_toggle_b;
    private JButton      _hide_panel_b;
    private final static String HIDE_PANEL_TIP = "Hide control panel: more room for the tree; the arrow at the "
            + "window's left edge, or the View menu, brings it back";
    // The layout row: one toggle per PRIMARY DISPLAY TYPE (rectangular root-left/top/bottom, circular, unrooted)
    // in a single exclusive group, so any layout is one click from any other.
    private final EnumMap<LayoutIcon.Kind, JToggleButton> _layout_buttons = new EnumMap<>(LayoutIcon.Kind.class);
    private ButtonGroup _layout_buttongroup;
    // The rectangular sub-style (Square/Euro/Rounded/Triangular, chosen in Settings) to come BACK to when one of
    // the three rectangular orientations is picked after a trip through circular/unrooted -- otherwise a Rounded
    // tree would silently return as Square. Kept current by syncLayoutButtons() from the live tree.
    private Options.PHYLOGENY_GRAPHICS_TYPE _last_rectangular_style = Options.PHYLOGENY_GRAPHICS_TYPE.RECTANGULAR;
    // Tree checkboxes
    private JCheckBox _display_internal_data;
    private JCheckBox _display_external_data;
    private JLabel _domain_display_label;
    private JTextField _domain_structure_evalue_thr_tf;
    private List<Options.PHYLOGENY_DISPLAY_TYPE> _tree_display_types;
    private JCheckBox _dynamically_hide_data;
    private JButton _incr_domain_structure_evalue_thr;
    private final MainPanel _mainpanel;
    private JCheckBox _node_desc_popup_cb;
    private JButton _order;
    // The "order all" (ladderize) button toggles between the two ladderize directions (larger vs smaller clades
    // drawn first) and shows the current one on its icon. _order_ascending == true means the LARGER clade is
    // drawn first at each node (PhylogenyMethods.orderAppearance with order=true). syncOrderButtonIconToTree
    // re-derives this from the tree after an Undo/Redo, so the icon stays in sync with the restored tree.
    private static final int  LADDERIZE_ICON_SIZE       = 12;
    private static final Icon LADDERIZE_ICON_ASCENDING  = new LadderizeIcon(true, LADDERIZE_ICON_SIZE);
    private static final Icon LADDERIZE_ICON_DESCENDING = new LadderizeIcon(false, LADDERIZE_ICON_SIZE);
    private boolean           _order_ascending          = false;
    private boolean _search_fields_root_free = false;
    private JButton _return_to_whole_tree;
    private JButton _return_to_super_tree;
    // Search
    private JLabel _search_found_label_0;
    private JLabel _search_found_label_1;
    private JButton _search_reset_button_0;
    private JButton _search_reset_button_1;
    private JTextField _search_tf_0;
    private JTextField _search_tf_1;
    private JButton _search_prev_button; // next/previous step-through of the search/selection hits
    private JButton _search_next_button;
    private JLabel _search_nav_label;    // "k / N"
    private JPanel _search_nav_panel;    // whole row; hidden while there are no hits
    private JCheckBox _show_domain_architectures;
    private JCheckBox _write_branch_length_values;
    private JCheckBox _show_events;
    private JCheckBox _show_gene_names;
    private JCheckBox _show_msa_cb;
    private JCheckBox _show_genes_cb;
    private JCheckBox _show_branch_events_cb;
    private JCheckBox _color_branches_cb;
    private JCheckBox _show_node_names;
    private JCheckBox _shorten_labels_cb;
    private JCheckBox _show_properties_cb;
    private JCheckBox _show_seq_names;
    private JCheckBox _show_seq_symbols;
    private JCheckBox _show_sequence_acc;
    private JCheckBox _show_taxo_code;
    private JCheckBox _show_taxo_rank;
    private JCheckBox _show_taxo_common_names;
    private JCheckBox _show_taxo_scientific_names;
    private JButton _show_whole;
    private JButton _expand_y;
    private JButton _fit_width;
    private Map<String, Color> _species_colors;
    private JButton _uncollapse_all;
    private JCheckBox _width_branches;
    private JCheckBox _write_confidence;
    private JButton _zoom_in_domain_structure;
    private JButton _zoom_in_x;
    private JButton _zoom_in_y;
    private JLabel _zoom_label;
    private JButton _zoom_out_domain_structure;
    private JButton _zoom_out_x;
    private JButton _zoom_out_y;
    // tip-label font size (replaces the old "Font Size" menu); the slider is the user-chosen size
    private JLabel  _font_size_label;
    private JSlider _font_size_slider;
    private JLabel  _node_size_label;
    private JSlider _node_size_slider;
    // how much of the width the TREE keeps before the tracks beside it get any (LayoutWidthBudget)
    private JLabel  _tree_share_label;
    private final static String NO_EFFECT = " (no effect)";
    private JSlider _tree_share_slider;
    private boolean _tree_share_slider_is_being_set;
    private boolean _node_slider_is_being_set;
    private boolean _font_slider_is_being_set; // guard so programmatic slider updates don't re-apply
    // "Display Data" checkboxes are shown only when the current tree actually carries the
    // corresponding data (so the panel is not a wall of toggles that silently do nothing). This
    // maps each option constant to its wrapper panel (so a whole row can be collapsed/shown) and
    // caches the last presence scan, keyed by tree identity so pure navigation reuses it.
    private final Map<DisplayOption, JPanel> _checkbox_panels = new EnumMap<DisplayOption, JPanel>(DisplayOption.class);
    private Set<DisplayOption>         _data_presence;
    private Phylogeny                  _data_presence_for;
    // The data-dependent checkboxes (Node Name is intentionally NOT here: it is always shown). Their
    // visibility tracks scanForDataPresence over the whole loaded tree.
    private final static DisplayOption[] DATA_GATED_CHECKBOXES   = {
            DisplayOption.SHOW_TAX_CODE, DisplayOption.SHOW_TAXONOMY_SCIENTIFIC_NAMES,
            DisplayOption.SHOW_TAXONOMY_COMMON_NAMES, DisplayOption.SHOW_TAX_RANK, DisplayOption.SHOW_SEQ_NAMES,
            DisplayOption.SHOW_GENE_NAMES, DisplayOption.SHOW_SEQ_SYMBOLS, DisplayOption.SHOW_SEQUENCE_ACC,
            DisplayOption.WRITE_CONFIDENCE_VALUES, DisplayOption.WRITE_BRANCH_LENGTH_VALUES,
            DisplayOption.WRITE_EVENTS, DisplayOption.SHOW_DOMAIN_ARCHITECTURES, DisplayOption.SHOW_MSA,
            DisplayOption.SHOW_GENES, DisplayOption.SHOW_PROPERTIES, DisplayOption.USE_STYLE,
            DisplayOption.WIDTH_BRANCHES, DisplayOption.SHORTEN_LABELS, DisplayOption.SHOW_BRANCH_EVENTS };

    ControlPanel(final MainPanel ap, final Configuration configuration) {
        init();
        _mainpanel = ap;
        _configuration = configuration;
        // modern look-and-feels: a little breathing room instead of the legacy bevel
        setBorder(BorderFactory.createEmptyBorder(4, 4, 4, 4));
        setLayout(new GridBagLayout());
        setupControls();
    }

    // ---- Vertical layout of the control-panel rows ------------------------------------------
    // Rows are stacked in a single column. Each row added via add(...) gets a top gap; the gap
    // for the NEXT row can be overridden with nextRowGap(...) to separate visual groups. Unlike
    // the old GridLayout, a hidden row (e.g. the domain-display controls when the tree has no
    // domains) takes up no vertical space.
    private static final int ROW_GAP     = 2;   // default gap between rows within a group
    private static final int SECTION_GAP = 10;  // gap above a new visual group
    private static final int TIGHT_GAP   = 4;   // a deliberately small (but non-zero) gap
    private int              _next_row_top_gap = ROW_GAP + 2; // top margin above the very first row

    /** One-shot: sets the vertical gap above the next row added to the control panel. */
    private void nextRowGap(final int px) {
        _next_row_top_gap = px;
    }

    // Give every plain add(component) call a single full-width column cell with the pending top
    // gap, so the existing setup code keeps working while we control inter-group spacing.
    @Override
    protected void addImpl(final Component comp, final Object constraints, final int index) {
        if ((constraints == null) && (getLayout() instanceof GridBagLayout)) {
            final GridBagConstraints gbc = new GridBagConstraints();
            gbc.gridx = 0;
            gbc.gridy = GridBagConstraints.RELATIVE;
            gbc.weightx = 1.0;
            gbc.fill = GridBagConstraints.HORIZONTAL;
            gbc.anchor = GridBagConstraints.PAGE_START;
            gbc.insets = new Insets(_next_row_top_gap, 0, 0, 0);
            _next_row_top_gap = ROW_GAP;
            super.addImpl(comp, gbc, index);
        } else {
            super.addImpl(comp, constraints, index);
        }
    }

    /** A vertical filler added last so the rows stay top-aligned if the panel is taller than its content. */
    private void addControlPanelGlue() {
        final GridBagConstraints gbc = new GridBagConstraints();
        gbc.gridx = 0;
        gbc.gridy = GridBagConstraints.RELATIVE;
        gbc.weighty = 1.0;
        gbc.fill = GridBagConstraints.VERTICAL;
        add(new JLabel(""), gbc);
    }

    /**
     * Handle an action.
     */
    @Override
    public void actionPerformed(final ActionEvent e) {
        try {
            final TreePanel tp = getMainPanel().getCurrentTreePanel();
            if (tp == null) {
                return;
            }
            if (e.getSource() == _color_by_property_cb) {
                final Object sel = _color_by_property_cb.getSelectedItem();
                tp.setColorByPropertyRef(
                        ((sel == null) || COLOR_BY_PROPERTY_NONE.equals(sel)) ? null : sel.toString());
                tp.repaint();
            } else if (e.getSource() == _size_by_property_cb) {
                final Object sel = _size_by_property_cb.getSelectedItem();
                tp.setSizeByPropertyRef(
                        ((sel == null) || COLOR_BY_PROPERTY_NONE.equals(sel)) ? null : sel.toString());
                tp.repaint();
            } else if (e.getSource() == _ancestral_pie_property_cb) {
                final Object sel = _ancestral_pie_property_cb.getSelectedItem();
                tp.setAncestralPieTrait(
                        ((sel == null) || COLOR_BY_PROPERTY_NONE.equals(sel)) ? null : sel.toString());
                tp.repaint();
            } else if ((e.getSource() == _branch_length_time_tb) || (e.getSource() == _branch_length_div_tb)) {
                // Dispatch on the INDEX, not the text: the divergence entry is relabelled per tree when the
                // number is DERIVED ("Divergence (from clock rate)"), so matching on the string would silently
                // stop working for exactly the trees this was generalized to support. Item 0 is always TIME.
                // setBranchLengthMode is self-contained: it rewrites the branch lengths, swaps the distance unit +
                // time axis, and re-fits to the viewport (a reversible display mode -- no setEdited / no undo).
                tp.setBranchLengthMode(( e.getSource() == _branch_length_div_tb )
                        ? BranchLengthLayout.MODE.DIVERGENCE
                        : BranchLengthLayout.MODE.TIME);
            } else if (e.getSource() == _show_genes_cb) {
                // as the domain track: switching it on re-fits the (now wider) tree, and in a radial layout the
                // arrows ride the spokes, so the labels must too
                if (_show_genes_cb.isSelected()) {
                    final MainFrame mf = getMainFrame();
                    if (mf != null) {
                        mf.enableRadialLabelsIfDomainsInRadialLayout();
                    }
                    fitWidth();
                } else {
                    displayedPhylogenyMightHaveChanged(true);
                }
            } else if (e.getSource() == _show_domain_architectures) {
                reRunSearches();
                // When the user switches domains ON, re-fit the (now wider) tree horizontally so the
                // domains actually become visible -- otherwise it looks like nothing happened. The
                // horizontal-only fit keeps the user's vertical zoom; turning domains OFF just repaints.
                if (_show_domain_architectures.isSelected()) {
                    final MainFrame mf = getMainFrame();
                    if (mf != null) {
                        // radial layout: turning domains on auto-enables "Radial Labels" so they actually show
                        mf.enableRadialLabelsIfDomainsInRadialLayout();
                    }
                    fitWidth();
                } else {
                    displayedPhylogenyMightHaveChanged(true);
                }
            } else if ((tp != null) && (tp.getPhylogeny() != null)) {
                // A user P/A/C click both sets the current tab's display type AND records it as the persisted global
                // DEFAULT (so it survives a restart and opens future branch-length trees the same way). This runs
                // only for a real click -- setTreeDisplayType's setSelected(true) does not fire actionPerformed --
                // so the internal callers (load auto-detect / tabChanged / reset) can't clobber the saved preference.
                if (e.getSource() == getDisplayAsUnalignedPhylogramRb()) {
                    setTreeDisplayType(Options.PHYLOGENY_DISPLAY_TYPE.UNALIGNED_PHYLOGRAM);
                    getOptions().setPhylogenyDisplayType(Options.PHYLOGENY_DISPLAY_TYPE.UNALIGNED_PHYLOGRAM);
                    showWhole();
                }
                if (e.getSource() == getDisplayAsAlignedPhylogramRb()) {
                    setTreeDisplayType(Options.PHYLOGENY_DISPLAY_TYPE.ALIGNED_PHYLOGRAM);
                    getOptions().setPhylogenyDisplayType(Options.PHYLOGENY_DISPLAY_TYPE.ALIGNED_PHYLOGRAM);
                    showWhole();
                }
                if (e.getSource() == getDisplayAsCladogramRb()) {
                    setTreeDisplayType(Options.PHYLOGENY_DISPLAY_TYPE.CLADOGRAM);
                    getOptions().setPhylogenyDisplayType(Options.PHYLOGENY_DISPLAY_TYPE.CLADOGRAM);
                    showWhole();
                }
                // Zoom buttons
                // Zoom buttons are labeled by SCREEN direction (X = horizontal, Y = vertical); the screen-oriented
                // helpers flip depth<->breadth automatically in a vertical orientation.
                else if (e.getSource() == _zoom_in_x) {
                    // In a radial layout X+ becomes "Rotate clockwise" (X/Y zoom both drive the one radial diameter,
                    // so the second axis is free); otherwise it is the horizontal zoom-in.
                    if (isRadialLayout()) {
                        buttonMove(e, true, part -> tp.rotateRadial(true, part));
                    } else {
                        buttonZoom(e, (f, xc) -> zoomInScreenX(f, xc), AptxConstants.BUTTON_ZOOM_IN_FACTOR,
                                AptxConstants.BUTTON_ZOOM_IN_X_CORRECTION_FACTOR);
                    }
                } else if (e.getSource() == _zoom_in_y) {
                    buttonZoom(e, (f, xc) -> zoomInScreenY(f, xc), AptxConstants.BUTTON_ZOOM_IN_FACTOR,
                            AptxConstants.BUTTON_ZOOM_IN_X_CORRECTION_FACTOR);
                } else if (e.getSource() == _zoom_out_x) {
                    // In a radial layout X- becomes "Rotate counter-clockwise" (see _zoom_in_x above).
                    if (isRadialLayout()) {
                        buttonMove(e, true, part -> tp.rotateRadial(false, part));
                    } else {
                        buttonZoom(e, (f, xc) -> zoomOutScreenX(f, xc), AptxConstants.BUTTON_ZOOM_OUT_FACTOR,
                                AptxConstants.BUTTON_ZOOM_OUT_X_CORRECTION_FACTOR);
                    }
                } else if (e.getSource() == _zoom_out_y) {
                    buttonZoom(e, (f, xc) -> zoomOutScreenY(f, xc), AptxConstants.BUTTON_ZOOM_OUT_FACTOR,
                            AptxConstants.BUTTON_ZOOM_OUT_X_CORRECTION_FACTOR);
                } else if (e.getSource() == _show_whole) {
                    displayedPhylogenyMightHaveChanged(true);
                    showWhole();
                } else if (e.getSource() == _expand_y) {
                    expandYToFitLabels();
                } else if (e.getSource() == _fit_width) {
                    // "W" is fit-width in a horizontal rectangular tree, fit-height ("H") in a vertical one, and the
                    // node-label-direction flip ("L") in a radial layout (where fit-width duplicates "F").
                    if (isRadialLayout()) {
                        // toggleNodeLabelDirection() refreshes the row itself, so the state glyph already
                        // ends up showing the direction the button will switch TO next
                        toggleNodeLabelDirection();
                    } else if (isVerticalOrientation()) {
                        fitHeight();
                    } else {
                        fitWidth();
                    }
                } else if (e.getSource() == _return_to_whole_tree) {
                    returnedToWholeTreePressed();
                } else if (e.getSource() == _return_to_super_tree) {
                    returnedToSuperTreePressed();
                } else if (e.getSource() == _order) {
                    orderPressed(tp);
                } else if (e.getSource() == _uncollapse_all) {
                    uncollapseAll(tp);
                    displayedPhylogenyMightHaveChanged(false);
                } else if (e.getSource() == _zoom_in_domain_structure) {
                    _mainpanel.getCurrentTreePanel().zoomInDomainStructure();
                    afterDomainWidthStep();
                } else if (e.getSource() == _zoom_out_domain_structure) {
                    _mainpanel.getCurrentTreePanel().zoomOutDomainStructure();
                    afterDomainWidthStep();
                } else if (e.getSource() == _decr_domain_structure_evalue_thr) {
                    _mainpanel.getCurrentTreePanel().decreaseDomainStructureEvalueThresholdExp();
                    reRunSearches();
                    displayedPhylogenyMightHaveChanged(true);
                } else if (e.getSource() == _incr_domain_structure_evalue_thr) {
                    _mainpanel.getCurrentTreePanel().increaseDomainStructureEvalueThresholdExp();
                    reRunSearches();
                    displayedPhylogenyMightHaveChanged(true);
                } else if (e.getSource() == _search_tf_0) {
                    search0();
                } else if (e.getSource() == _search_tf_1) {
                    search1();
                } else if ((_dynamically_hide_data != null) && (e.getSource() == _dynamically_hide_data)
                        && !_dynamically_hide_data.isSelected()) {
                    setDynamicHidingIsOn(false);
                    displayedPhylogenyMightHaveChanged(true);
                } else {
                    displayedPhylogenyMightHaveChanged(true);
                }
            }
            tp.requestFocus();
            tp.requestFocusInWindow();
            tp.requestFocus();
        } catch (final Exception ex) {
            AptxUtil.unexpectedException(ex);
        } catch (final Error err) {
            AptxUtil.unexpectedError(err);
        }
    }

    void orderPressed(final TreePanel tp) {
        DESCENDANT_SORT_PRIORITY pri = DESCENDANT_SORT_PRIORITY.NODE_NAME;
        if (isShowTaxonomyScientificNames() || isShowTaxonomyCode()) {
            pri = DESCENDANT_SORT_PRIORITY.TAXONOMY;
        } else if (isShowSeqNames() || isShowSeqSymbols() || isShowGeneNames()) {
            pri = DESCENDANT_SORT_PRIORITY.SEQUENCE;
        }
        tp.pushUndoCheckpoint("Ladderize"); // reversible tree-data mutation (reorders sibling clades)
        // flip to the opposite ladderize direction, apply it, and show it on the button icon
        _order_ascending = !_order_ascending;
        PhylogenyMethods.orderAppearance(tp.getPhylogeny().getRoot(), _order_ascending, true, pri);
        _order.setIcon(_order_ascending ? LADDERIZE_ICON_ASCENDING : LADDERIZE_ICON_DESCENDING);
        final Phylogeny phy = tp.getPhylogeny();
        final String prov = TreePanelUtil.ladderizeProvenanceSentence(true, _order_ascending, phy.getName(),
                phy.getNumberOfExternalNodes());
        final String existing = phy.getDescription();
        phy.setDescription(ForesterUtil.isEmpty(existing) ? prov : existing + " " + prov);
        tp.setNodeInPreorderToNull();
        tp.getPhylogeny().externalNodesHaveChanged();
        tp.getPhylogeny().clearHashIdToNodeMap();
        tp.getPhylogeny().recalculateNumberOfExternalDescendants(true);
        tp.resetNodeIdToDistToLeafMap();
        tp.setEdited(true);
        displayedPhylogenyMightHaveChanged(true);
    }

    /**
     * Re-syncs the "order all" toggle state + button icon to the currently displayed tree's actual ladderize
     * direction. Called after an Undo/Redo (which restores the tree but not view state), so the icon reflects
     * the restored tree instead of the pre-undo direction. A tree that is not cleanly ladderized (mixed / no
     * unequal-sized sibling clades) falls back to the resting default. See {@link TreePanelUtil#ladderizeStateOf}.
     */
    void syncOrderButtonIconToTree(final TreePanel tp) {
        if ((tp == null) || (_order == null) || (tp.getPhylogeny() == null) || tp.getPhylogeny().isEmpty()) {
            return;
        }
        _order_ascending = Boolean.TRUE.equals(TreePanelUtil.ladderizeStateOf(tp.getPhylogeny().getRoot()));
        _order.setIcon(_order_ascending ? LADDERIZE_ICON_ASCENDING : LADDERIZE_ICON_DESCENDING);
    }

    // test hooks for the "order all" (ladderize) toggle + its two-state icon
    boolean isOrderAscendingForTest() {
        return _order_ascending;
    }

    Icon getOrderButtonIconForTest() {
        return _order.getIcon();
    }

    void returnedToSuperTreePressed() {
        // "R1": climb exactly one branch toward the root (not one navigation-stack frame, which
        // can span many levels when the user descended by clicking a leaf).
        getCurrentTreePanel().superTreeOneLevel();
    }

    void returnedToWholeTreePressed() {
        final TreePanel tp = getCurrentTreePanel();
        boolean changed = false;
        while (tp.isCurrentTreeIsSubtree()) {
            tp.superTree();
            changed = true;
        }
        if (changed) {
            showWhole();
        }
    }

    public JToggleButton getDisplayAsCladogramRb() {
        return _display_as_cladogram_rb;
    }

    public JToggleButton getDisplayAsAlignedPhylogramRb() {
        return _display_as_aligned_phylogram_rb;
    }

    public JToggleButton getDisplayAsUnalignedPhylogramRb() {
        return _display_as_unaligned_phylogram_rb;
    }

    public JCheckBox getDynamicallyHideData() {
        return _dynamically_hide_data;
    }

    public JCheckBox getNodeDescPopupCb() {
        return _node_desc_popup_cb;
    }

    public JCheckBox getShowEventsCb() {
        return _show_events;
    }

    public JCheckBox getUseVisualStylesCb() {
        return _use_visual_styles_cb;
    }

    public JCheckBox getWriteConfidenceCb() {
        return _write_confidence;
    }

    public boolean isShowProperties() {
        return ((_show_properties_cb != null) && _show_properties_cb.isSelected());
    }

    private List<Options.PHYLOGENY_DISPLAY_TYPE> getTreeDisplayTypes() {
        return _tree_display_types;
    }

    final private MainFrame getMainFrame() {
        return getMainPanel().getMainFrame();
    }

    private void init() {
        _tree_display_types = new ArrayList<Options.PHYLOGENY_DISPLAY_TYPE>();
        setSpeciesColors(new HashMap<String, Color>());
    }

    /** The per-tab display type, package-visible so the figure spec can capture it. Null for an index with no
     *  tab (a panel that is still being built), rather than an index-out-of-bounds. */
    Options.PHYLOGENY_DISPLAY_TYPE treeDisplayTypeAt(final int index) {
        if ((index < 0) || (index >= getTreeDisplayTypes().size())) {
            return null;
        }
        return getTreeDisplayType(index);
    }

    private Options.PHYLOGENY_DISPLAY_TYPE getTreeDisplayType(final int index) {
        return getTreeDisplayTypes().get(index);
    }

    private void search0(final MainPanel main_panel, final Phylogeny tree, final String query_str) {
        getSearchFoundCountsLabel0().setVisible(true);
        getSearchResetButton0().setEnabled(true);
        getSearchResetButton0().setVisible(true);
        final Set<Long> nodes = runSearch(tree, (SearchField) _search_field_0.getSelectedItem(),
                (SearchMode) _search_mode_0.getSelectedItem(), query_str, _search_range_tf_0.getText());
        if ((nodes != null) && !nodes.isEmpty()) {
            // Hand the finished set to the panel in one call: setFoundNodes0 is the chokepoint that resets the
            // step-through position (only when the hit set actually changed) and refreshes the "k / N" navigator.
            main_panel.getCurrentTreePanel().setFoundNodes0(nodes);
            setSearchFoundCountsOnLabel0(nodes.size());
        } else {
            setSearchFoundCountsOnLabel0(0);
            searchReset0();
        }
    }

    private void search1(final MainPanel main_panel, final Phylogeny tree, final String query_str) {
        getSearchFoundCountsLabel1().setVisible(true);
        getSearchResetButton1().setEnabled(true);
        getSearchResetButton1().setVisible(true);
        final Set<Long> nodes = runSearch(tree, (SearchField) _search_field_1.getSelectedItem(),
                (SearchMode) _search_mode_1.getSelectedItem(), query_str, _search_range_tf_1.getText());
        if ((nodes != null) && !nodes.isEmpty()) {
            main_panel.getCurrentTreePanel().setFoundNodes1(nodes); // see search0: single chokepoint for the reset+nav
            setSearchFoundCountsOnLabel1(nodes.size());
        } else {
            setSearchFoundCountsOnLabel1(0);
            searchReset1();
        }
    }

    /**
     * Runs one search box against {@code tree} using its chosen {@link SearchField} and {@link SearchMode} plus
     * the two shared modifiers (Match Case, Inverse). For a NUMERIC field, {@code value} is the operand (the low
     * bound for {@link SearchMode#RANGE}) and {@code range_high} the range upper bound. For a TEXT field the
     * legacy multi-term combinators apply to {@code value}: ',' = OR and '+' = AND. Inverse is applied ONCE at the
     * end as the complement over data-bearing nodes, but only for an actual query (a separator-only text query or
     * an incomplete range produces no terms and resets, rather than selecting the whole tree).
     */
    private Set<Long> runSearch(final Phylogeny tree, final SearchField field, final SearchMode mode, String value,
                                final String range_high) {
        // guard: field and mode must be the same kind; a transient mismatch (should be reconciled first) must
        // reset the search, never build a mismatched SearchSpec (which throws -> an unexpected-exception dialog).
        if ((field == null) || (mode == null) || (field.isNumeric() != mode.isNumeric())) {
            return null;
        }
        final boolean inverse = (_search_inverse_cb != null) && _search_inverse_cb.isSelected();
        value = (value == null) ? "" : value.replaceAll("\\s+", " ").trim();
        final Set<Long> nodes = new HashSet<>();
        boolean any_term = false; // whether an actual query was run (so Inverse selects the complement, not all)
        if (field.isNumeric()) {
            final String hi = (range_high == null) ? "" : range_high.trim();
            final Double lo_num = SearchMatcher.parseFiniteDouble(value);
            final Double hi_num = SearchMatcher.parseFiniteDouble(hi);
            // an actual numeric query needs a PARSEABLE operand (both bounds for a range); an unparseable operand
            // is a no-op that must reset -- with Inverse on it must NOT select the whole tree (the Phase-2 rule).
            any_term = (mode == SearchMode.RANGE) ? ((lo_num != null) && (hi_num != null)) : (lo_num != null);
            if (any_term) {
                nodes.addAll(SearchMatcher.search(
                        new SearchSpec(field, mode, value, hi.isEmpty() ? null : hi, false, false), tree));
            }
        } else {
            final boolean case_sensitive = (_search_case_sensitive_cb != null)
                    && _search_case_sensitive_cb.isSelected();
            // ',' OR and '+' AND only apply to plain text matching, not to regular expressions (which can contain
            // those characters), consistent with the legacy behaviour.
            final boolean splittable = (mode != SearchMode.REGEX);
            final String[] or_terms = (splittable && (value.indexOf(',') >= 0)) ? value.split(",+")
                    : new String[] { value };
            for (String or_term : or_terms) {
                or_term = or_term.trim();
                if (ForesterUtil.isEmpty(or_term)) {
                    continue;
                }
                any_term = true;
                if (splittable && (or_term.indexOf('+') > 0)) {
                    nodes.addAll(searchLogicalAnd(tree, field, mode, or_term.split("\\++"), case_sensitive));
                } else {
                    nodes.addAll(SearchMatcher
                            .search(new SearchSpec(field, mode, or_term, null, case_sensitive, false), tree));
                }
            }
        }
        return (inverse && any_term) ? complement(tree, field, nodes) : nodes;
    }

    /** The nodes matching EVERY '+'-separated term (positive) -- the intersection of the per-term matches. */
    private static Set<Long> searchLogicalAnd(final Phylogeny tree, final SearchField field, final SearchMode mode,
                                              final String[] and_terms, final boolean case_sensitive) {
        Set<Long> acc = null;
        for (String term : and_terms) {
            term = term.trim();
            if (ForesterUtil.isEmpty(term)) {
                continue;
            }
            final Set<Long> matches = new HashSet<>(
                    SearchMatcher.search(new SearchSpec(field, mode, term, null, case_sensitive, false), tree));
            if (acc == null) {
                acc = matches;
            } else {
                acc.retainAll(matches);
            }
        }
        return (acc == null) ? new HashSet<>() : acc;
    }

    /** The complement of {@code matched} over the nodes that CARRY {@code field} (the "Inverse" modifier): the
     *  inverse of a field-scoped search is over the nodes the field applies to, not every data-bearing node -- so
     *  e.g. "inverse of scientific-name = X" no longer selects tips that have no scientific name at all. Applies to
     *  text and numeric fields alike (see {@link SearchField#carries}). */
    private static Set<Long> complement(final Phylogeny tree, final SearchField field, final Set<Long> matched) {
        final Set<Long> out = new HashSet<>();
        for (final PhylogenyNode n : PhylogenyMethods.obtainAllNodesAsList(tree)) {
            if (!matched.contains(n.getId()) && field.carries(n)) {
                out.add(n.getId());
            }
        }
        return out;
    }

    /** The distinct existing values the value-autocomplete popup offers for one search box: the selected field's
     *  values across the current tree -- but only for a SPECIFIC text field in a non-regex mode. Empty (so no popup)
     *  for "Any text field" (a mixed value set, not a meaningful pick list), a numeric field (continuous), regex mode
     *  (a pattern, not a value), or no tree. Recomputed on each popup open (the popup does not cache), so it can never
     *  go stale against a tree/data edit. */
    private List<String> autocompleteValues(final boolean box_a) {
        final JComboBox<SearchField> fc = box_a ? _search_field_0 : _search_field_1;
        final JComboBox<SearchMode> mc = box_a ? _search_mode_0 : _search_mode_1;
        if ((fc == null) || (mc == null)) {
            return new ArrayList<String>();
        }
        final SearchField f = (SearchField) fc.getSelectedItem();
        final SearchMode m = (SearchMode) mc.getSelectedItem();
        if ((f == null) || (m == null) || f.isNumeric() || (f.kind() == SearchField.Kind.ANY_TEXT)
                || (m == SearchMode.REGEX)) {
            return new ArrayList<String>();
        }
        final Phylogeny phy = (getMainPanel() == null) ? null : getMainPanel().getCurrentPhylogeny();
        final TreePanel tp = (getMainPanel() == null) ? null : getMainPanel().getCurrentTreePanel();
        // a search looks at every tip, also those Show Only Matches holds back: so do its suggestions
        return (tp == null) ? SearchField.distinctValues(phy, f) : tp.readWholeTree(() -> SearchField.distinctValues(phy, f));
    }

    /** Whether a key does NOT modify the query text -- arrows / caret navigation, and the autocomplete popup's
     *  Down/Up/Escape/Tab. The value fields re-run the search on keyReleased; skipping these keeps arrowing through the
     *  suggestion popup (or moving the caret) from re-running the whole search on every keypress. ENTER is deliberately
     *  NOT here -- it still runs the search (a plain Enter, or after accepting a suggestion). */
    static boolean isNonEditingKey(final int key_code) {
        switch (key_code) {
            case KeyEvent.VK_UP:
            case KeyEvent.VK_DOWN:
            case KeyEvent.VK_LEFT:
            case KeyEvent.VK_RIGHT:
            case KeyEvent.VK_HOME:
            case KeyEvent.VK_END:
            case KeyEvent.VK_PAGE_UP:
            case KeyEvent.VK_PAGE_DOWN:
            case KeyEvent.VK_ESCAPE:
            case KeyEvent.VK_TAB:
            case KeyEvent.VK_SHIFT:
            case KeyEvent.VK_CONTROL:
            case KeyEvent.VK_ALT:
            case KeyEvent.VK_META:
                return true;
            default:
                return false;
        }
    }

    /** Closes a box's value-autocomplete popup (and drops its cached session values), e.g. when its field or mode
     *  changed so the value set / eligibility differs; the next focus/keystroke recomputes from the live tree. */
    private void dismissAutocomplete(final boolean box_a) {
        final SearchValueAutocomplete ac = box_a ? _search_autocomplete_0 : _search_autocomplete_1;
        if (ac != null) {
            ac.endSession();
        }
    }

    /** The match mode a box is set to, so its suggestion list filters the way the search will match (JS parity). */
    private SearchMode currentSearchMode(final boolean box_a) {
        final JComboBox<SearchMode> mc = box_a ? _search_mode_0 : _search_mode_1;
        final Object m = (mc == null) ? null : mc.getSelectedItem();
        return (m instanceof SearchMode) ? (SearchMode) m : SearchMode.CONTAINS;
    }

    /** Test hook: the value-autocomplete candidate list for a box (see {@link #autocompleteValues(boolean)}). */
    List<String> autocompleteValuesForTest(final boolean box_a) {
        return autocompleteValues(box_a);
    }

    private void setTreeDisplayType(final int index, final Options.PHYLOGENY_DISPLAY_TYPE t) {
        getTreeDisplayTypes().set(index, t);
    }

    private void setupDisplayCheckboxes() {
        addDisplayCheckbox(DisplayOption.DYNAMICALLY_HIDE_DATA);
        addDisplayCheckbox(DisplayOption.NODE_DATA_POPUP);
        addDisplayCheckbox(DisplayOption.DISPLAY_INTERNAL_DATA);
        addDisplayCheckbox(DisplayOption.DISPLAY_EXTERNAL_DATA);
        addDisplayCheckbox(DisplayOption.USE_STYLE);
        addDisplayCheckbox(DisplayOption.WIDTH_BRANCHES);
        addDisplayCheckbox(DisplayOption.COLOR_BRANCHES);
        final JLabel label = new JLabel("Display Data:");
        bold(label);
        add(label);
        addDisplayCheckbox(DisplayOption.SHOW_NODE_NAMES);
        addDisplayCheckbox(DisplayOption.SHORTEN_LABELS);
        addDisplayCheckbox(DisplayOption.SHOW_TAX_CODE);
        addDisplayCheckbox(DisplayOption.SHOW_TAXONOMY_SCIENTIFIC_NAMES);
        addDisplayCheckbox(DisplayOption.SHOW_TAXONOMY_COMMON_NAMES);
        addDisplayCheckbox(DisplayOption.SHOW_TAX_RANK);
        addDisplayCheckbox(DisplayOption.SHOW_SEQ_NAMES);
        addDisplayCheckbox(DisplayOption.SHOW_GENE_NAMES);
        addDisplayCheckbox(DisplayOption.SHOW_SEQ_SYMBOLS);
        addDisplayCheckbox(DisplayOption.SHOW_SEQUENCE_ACC);
        addDisplayCheckbox(DisplayOption.WRITE_CONFIDENCE_VALUES);
        addDisplayCheckbox(DisplayOption.WRITE_BRANCH_LENGTH_VALUES);
        addDisplayCheckbox(DisplayOption.SHOW_BRANCH_EVENTS);
        addDisplayCheckbox(DisplayOption.SHOW_DOMAIN_ARCHITECTURES);
        addDisplayCheckbox(DisplayOption.SHOW_MSA);
        addDisplayCheckbox(DisplayOption.SHOW_GENES);
        addDisplayCheckbox(DisplayOption.WRITE_EVENTS);
        addDisplayCheckbox(DisplayOption.SHOW_PROPERTIES);
        // Data-dependent checkboxes start hidden; the first scan of the loaded tree reveals only the
        // ones whose data is actually present (Node Name is intentionally always shown).
        for (final DisplayOption which : DATA_GATED_CHECKBOXES) {
            final JPanel p = _checkbox_panels.get(which);
            if (p != null) {
                p.setVisible(false);
            }
        }
    }

    // Build a "Display Data" checkbox and set its initial checked state. Whether it is actually
    // visible is then governed by updateDataCheckboxVisibility (data presence in the current tree).
    private void addDisplayCheckbox(final DisplayOption which) {
        addCheckbox(which, which.title());
        setCheckbox(which, which.isCheckedByDefault());
    }

    private void setVisibilityOfDomainStrucureControls() {
        if (_zoom_in_domain_structure != null) {
            final MainFrame mf = getMainFrame();
            if (mf != null) {
                if (isShowDomainArchitectures()) {
                    _domain_display_label.setVisible(true);
                    _zoom_in_domain_structure.setVisible(true);
                    _zoom_out_domain_structure.setVisible(true);
                    _decr_domain_structure_evalue_thr.setVisible(true);
                    _incr_domain_structure_evalue_thr.setVisible(true);
                    _domain_structure_evalue_thr_tf.setVisible(true);
                } else {
                    _domain_display_label.setVisible(false);
                    _zoom_in_domain_structure.setVisible(false);
                    _zoom_out_domain_structure.setVisible(false);
                    _decr_domain_structure_evalue_thr.setVisible(false);
                    _incr_domain_structure_evalue_thr.setVisible(false);
                    _domain_structure_evalue_thr_tf.setVisible(false);
                }
            }
        }
    }

    void activateButtonsToReturnToSuperTree() {
        // FlatLaf greys the button chrome itself and the glyphs fade themselves (ControlButtonIcon.inkFor),
        // so enabling is all that is needed -- no manual accent color
        _return_to_whole_tree.setEnabled(true);
        _return_to_super_tree.setEnabled(true);
    }

    void activateButtonToUncollapseAll() {
        _uncollapse_all.setEnabled(true);
    }

    /**
     * Add zoom and quick edit buttons. (Last modified 8/9/04)
     */
    void addButtons() {
        final JPanel x_panel = new JPanel(new GridLayout(1, 1, 0, 0));
        final JPanel y_panel = new JPanel(new GridLayout(1, 5, 0, 0));
        final JPanel z_panel = new JPanel(new GridLayout(1, 1, 0, 0));
        final JPanel o_panel = new JPanel(new GridLayout(1, 4, 0, 0));
        nextRowGap(SECTION_GAP);
        add(_zoom_label = new JLabel("Zoom:"));
        bold(_zoom_label);
        add(x_panel);
        add(y_panel);
        add(z_panel);
        _zoom_in_x = new TypomaticJButton("X+");
        _zoom_out_x = new TypomaticJButton("X-");
        _zoom_in_y = new TypomaticJButton("Y+");
        _zoom_out_y = new TypomaticJButton("Y-");
        _show_whole = new JButton(controlIcon(ControlButtonIcon.Kind.FIT_ALL));
        describe(_show_whole, "Fit and center tree display [Alt+C, Home, or Esc]");
        _expand_y = new JButton(controlIcon(ControlButtonIcon.Kind.EXPAND_VERTICAL));
        describe(_expand_y,
                "Expand the tree in vertical direction so labels do not overlap at the current font size [Alt+E]");
        _fit_width = new JButton(controlIcon(ControlButtonIcon.Kind.FIT_WIDTH));
        describe(_fit_width, "Fit the tree to the window width, keeping the current vertical zoom [Alt+W]");
        _zoom_in_x.setToolTipText("Zoom in horizontally [Alt+Right or Shift+Alt+mousewheel]");
        _zoom_in_y.setToolTipText("Zoom in vertically [Alt+Up or Shift+mousewheel]");
        _zoom_out_x.setToolTipText("Zoom out horizontally [Alt+Left or Shift+Alt+mousewheel]");
        _zoom_out_y.setToolTipText("Zoom out vertically [Alt+Down or Shift+mousewheel]");
        _zoom_out_x.setPreferredSize(new Dimension(10, ZOOM_BUTTON_HEIGHT));
        _zoom_in_x.setPreferredSize(new Dimension(10, ZOOM_BUTTON_HEIGHT));
        _zoom_out_y.setPreferredSize(new Dimension(10, ZOOM_Y_BUTTON_HEIGHT));
        _zoom_in_y.setPreferredSize(new Dimension(10, ZOOM_Y_BUTTON_HEIGHT));
        _show_whole.setPreferredSize(new Dimension(10, ZOOM_BUTTON_HEIGHT));
        _expand_y.setPreferredSize(new Dimension(10, ZOOM_BUTTON_HEIGHT));
        _fit_width.setPreferredSize(new Dimension(10, ZOOM_BUTTON_HEIGHT));
        // The middle zoom row now holds five buttons (X- E F W X+); trim the default button
        // padding so the two-character X-/X+ labels still fit instead of being clipped to "...".
        final Insets tight = new Insets(2, 1, 2, 1);
        _zoom_out_x.setMargin(tight);
        _show_whole.setMargin(tight);
        _expand_y.setMargin(tight);
        _fit_width.setMargin(tight);
        _zoom_in_x.setMargin(tight);
        _return_to_whole_tree = new JButton(controlIcon(ControlButtonIcon.Kind.WHOLE_TREE));
        describe(_return_to_whole_tree,
                "Return all the way to the complete tree (if in a sub-tree) [Alt+Shift+R]");
        _return_to_whole_tree.setEnabled(false);
        _return_to_super_tree = new JButton(controlIcon(ControlButtonIcon.Kind.UP_ONE_LEVEL));
        describe(_return_to_super_tree,
                "Move up by one level towards the complete tree (if in a sub-tree) [Alt+R]");
        _return_to_super_tree.setEnabled(false);
        _order = new JButton(LADDERIZE_ICON_DESCENDING);
        _order.setToolTipText("Ladderize the whole tree; click again to flip the direction [Alt+O]");
        _uncollapse_all = new JButton(controlIcon(ControlButtonIcon.Kind.UNCOLLAPSE_ALL));
        describe(_uncollapse_all, "Uncollapse all [Alt+U]");
        // Four buttons share the bottom row (ladderize, whole-tree, up-one-level, uncollapse-all); trim the
        // default padding so they are not clipped
        // to "..." under FlatLaf's minimum button width.
        _order.setMargin(tight);
        _return_to_whole_tree.setMargin(tight);
        _return_to_super_tree.setMargin(tight);
        _uncollapse_all.setMargin(tight);
        addJButton(_zoom_in_y, x_panel);
        // X- E F W X+ : fit-everything sits in the MIDDLE of the cross row, flanked by the two directional
        // actions (expand-to-fit-labels, fit-one-axis), with the zooms at the ends
        addJButton(_zoom_out_x, y_panel);
        addJButton(_expand_y, y_panel);
        addJButton(_show_whole, y_panel);
        addJButton(_fit_width, y_panel);
        addJButton(_zoom_in_x, y_panel);
        addJButton(_zoom_out_y, z_panel);
        // tip-label font-size slider (replaces the retired "Font Size" menu)
        nextRowGap(SECTION_GAP);
        add(_font_size_label = new JLabel(fontSizeLabelText(AptxConstants.DEFAULT_TREE_FONT_SIZE)));
        bold(_font_size_label);
        _font_size_slider = new JSlider(TreeFontSet.MIN_FONT_SIZE, TreeFontSet.MAX_FONT_SIZE,
                AptxConstants.DEFAULT_TREE_FONT_SIZE);
        _font_size_slider.setToolTipText("Tip-label font size [PageUp/PageDown, Alt+Shift +/-, or Ctrl+Shift+mousewheel]");
        // a small preferred width so the slider does not widen the control panel; the full-width GridBag row
        // stretches it to the panel width (set by the comboboxes), like the zoom buttons do
        _font_size_slider.setPreferredSize(new Dimension(10, _font_size_slider.getPreferredSize().height));
        _font_size_slider.setBackground(getBackground());
        _font_size_slider.addChangeListener(e -> fontSizeSliderChanged());
        add(_font_size_slider);
        // node-size slider, directly under the font one: node size is changed often enough to deserve a control
        // rather than a trip into Settings, and it matches what Archaeopteryx.js offers.
        add(_node_size_label = new JLabel(nodeSizeLabelText(AptxConstants.DEFAULT_NODE_SHAPE_SIZE_DEFAULT)));
        bold(_node_size_label);
        _node_size_slider = new JSlider(NODE_SIZE_SLIDER_MIN, NODE_SIZE_SLIDER_MAX,
                AptxConstants.DEFAULT_NODE_SHAPE_SIZE_DEFAULT);
        _node_size_slider.setToolTipText("Size of the node shapes (Settings has the same value, and a wider range)");
        _node_size_slider.setPreferredSize(new Dimension(10, _node_size_slider.getPreferredSize().height));
        _node_size_slider.setBackground(getBackground());
        _node_size_slider.addChangeListener(e -> nodeSizeSliderChanged());
        add(_node_size_slider);
        // "Tree share": how much of the width the TREE itself keeps. Everything drawn beside it -- labels, domains,
        // the alignment, annotation columns, the legend column -- divides what is left. Without this the tree was
        // simply the remainder of several independent reservations, and on a tree carrying domains AND an alignment
        // that remainder went negative: the tree collapsed to a single line ("where is the tree?!").
        add(_tree_share_label = new JLabel(treeShareLabelText(AptxConstants.TREE_WIDTH_SHARE_DEFAULT)) {

            // as wide with or without " (no effect)", which comes and goes as the tree is fitted: where the fonts
            // make this the widest row, the panel changed its width with it, after the tree had been fitted beside it
            @Override
            public Dimension getPreferredSize() {
                final Dimension d = super.getPreferredSize();
                final String text = getText();
                if (!isPreferredSizeSet() && (getFont() != null) && !text.endsWith(NO_EFFECT)) {
                    d.width += getFontMetrics(getFont()).stringWidth(text + NO_EFFECT)
                            - getFontMetrics(getFont()).stringWidth(text);
                }
                return d;
            }
        });
        bold(_tree_share_label);
        _tree_share_slider = new JSlider(treeSharePercent(AptxConstants.TREE_WIDTH_SHARE_MIN),
                treeSharePercent(AptxConstants.TREE_WIDTH_SHARE_MAX),
                treeSharePercent(AptxConstants.TREE_WIDTH_SHARE_DEFAULT));
        _tree_share_slider.setToolTipText("The LEAST of the width the tree itself keeps; the tip labels, domains, alignment and metadata "
                + "columns share the rest. Greyed out when the tree already has more than the largest "
                + "share would give it, so nothing is competing for the width");
        _tree_share_slider.setPreferredSize(new Dimension(10, _tree_share_slider.getPreferredSize().height));
        _tree_share_slider.setBackground(getBackground());
        _tree_share_slider.addChangeListener(e -> treeShareSliderChanged());
        add(_tree_share_slider);
        nextRowGap(SECTION_GAP);
        add(o_panel);
        addJButton(_order, o_panel);
        addJButton(_return_to_whole_tree, o_panel);
        addJButton(_return_to_super_tree, o_panel);
        addJButton(_uncollapse_all, o_panel);
        nextRowGap(SECTION_GAP);
        setUpControlsForDomainStrucures();
        setVisibilityOfDomainStrucureControls();
    }

    /** Applies the slider value as the user font size AT ONCE, also while the slider is being dragged (Christian,
     *  2026-12-18): the tree follows the knob, one layout per size passed -- until one step of a drag (the layout and
     *  the paint after it) takes longer than {@link #FONT_DRAG_STEP_LIMIT_MS}: the rest of THAT drag then moves the
     *  label only and the tree follows on release, as it used to (a 250,000-tip tree with metadata needs 0.7 s a
     *  step). A bound in time, because the cost depends on the layout and the metadata as much as on the size -- and
     *  a bound in tips above it ({@link #FONT_DRAG_MAX_TIPS}; Christian, same day: "many users will have lower spec
     *  machines"), past which no step is tried at all: the time bound costs one slow step per drag to find out. */
    private void fontSizeSliderChanged() {
        if (_font_slider_is_being_set) {
            return;
        }
        final int size = _font_size_slider.getValue();
        _font_size_label.setText(fontSizeLabelText(size));
        final boolean dragging = _font_size_slider.getValueIsAdjusting();
        if (!dragging) {
            ++_font_drag; // whatever the last drag found out is forgotten: the next one tries again
            _font_drag_waits = false;
            if (_font_size_applied_in_drag == size) {
                _font_size_applied_in_drag = -1;
                return; // the release that ends a drag: this size is on screen already
            }
        }
        else if (_font_drag_waits || (getMainPanel().getTreeFontSet().getUserFontSize() == size) || fontDragTreeTooLarge()) {
            // a step of this drag was slow, or the tree is past the size at which none is tried: the tree follows
            // on release. Or nothing to do: pressing the knob is a change event of its own, at the size the tree has
            return;
        }
        _font_size_applied_in_drag = dragging ? size : -1;
        ++_font_size_applies;
        final long start = _font_step_clock.getAsLong();
        getMainPanel().getTreeFontSet().setUserFontSize(size);
        displayedPhylogenyMightHaveChanged(true);
        if (dragging) {
            // The paint this step asked for is ahead of this in the event queue, so by the time this runs the step
            // -- layout and paint -- is over and can be timed whole.
            final int drag = _font_drag;
            javax.swing.SwingUtilities.invokeLater(() -> {
                if ((drag == _font_drag) && (((_font_step_clock.getAsLong() - start) / 1000000L) > FONT_DRAG_STEP_LIMIT_MS)) {
                    _font_drag_waits = true;
                }
            });
        }
    }

    /**
     * Syncs the font-size slider + label to the font size currently <i>displayed</i> ({@code getLargeFont}),
     * so it tracks the overlap auto-fit too -- e.g. after F/E/W or a horizontal zoom shrink/grow the labels.
     */
    void updateFontSizeSlider() {
        if (_font_size_slider == null) {
            return;
        }
        final TreeFontSet tfs = getMainPanel().getTreeFontSet();
        if (tfs == null) {
            return;
        }
        // the large font can be auto-shrunk below the range for a paint; the slider shows it within the range
        final int size = TreeFontSet.clampSize(tfs.getLargeFont().getSize());
        if (_font_size_slider.getValue() != size) {
            _font_slider_is_being_set = true; // don't let setValue() re-trigger an apply
            _font_size_slider.setValue(size);
            _font_slider_is_being_set = false;
        }
        _font_size_label.setText(fontSizeLabelText(size));
    }

    private static String fontSizeLabelText(final int size) {
        return "Font size: " + size;
    }

    /** The everyday range. Settings offers 0..100 for the rare extreme; {@link #updateNodeSizeSlider} stretches
     *  the slider to fit such a value rather than silently clamping it (and so changing it on the next touch). */
    private static final int NODE_SIZE_SLIDER_MIN = 0;
    private static final int NODE_SIZE_SLIDER_MAX = 20;

    /** Applies the slider value as the default node-shape size (on release / discrete change). */
    private void nodeSizeSliderChanged() {
        if (_node_slider_is_being_set) {
            return;
        }
        final int size = _node_size_slider.getValue();
        _node_size_label.setText(nodeSizeLabelText(size)); // live feedback while dragging
        if (_node_size_slider.getValueIsAdjusting()) {
            return; // defer the (re)layout until the drag settles
        }
        getOptions().setDefaultNodeShapeSize((short) size);
        // NOT a bare repaint: the node half-box offsets each tip label, so the label reach -- and with it the
        // annotation columns, the alignment track and the scrollable width -- has to be recomputed.
        displayedPhylogenyMightHaveChanged(true);
    }

    /** Syncs the node-size slider + label to the current Options value (Settings, Reset to Defaults, a new tab). */
    void updateNodeSizeSlider() {
        if ((_node_size_slider == null) || (getOptions() == null)) {
            return;
        }
        final int size = Math.max(NODE_SIZE_SLIDER_MIN, getOptions().getDefaultNodeShapeSize());
        // The guard has to cover setMaximum TOO, not just setValue: a JSlider fires stateChanged for a model
        // change of any kind, so widening the range first would run the apply with the OLD value still in the
        // slider and write that back over the size we were asked to display.
        _node_slider_is_being_set = true;
        try {
            if (size > _node_size_slider.getMaximum()) {
                _node_size_slider.setMaximum(size); // show a Settings-set extreme instead of lying about it
            }
            if (_node_size_slider.getValue() != size) {
                _node_size_slider.setValue(size);
            }
        }
        finally {
            _node_slider_is_being_set = false;
        }
        _node_size_label.setText(nodeSizeLabelText(size));
    }

    private static int treeSharePercent(final double share) {
        return (int) Math.round(share * 100);
    }

    private static String treeShareLabelText(final double share) {
        return "Tree share: " + treeSharePercent(share) + "%";
    }

    /** Applies the slider value as the tree's guaranteed share of the width (on release / discrete change). */
    private void treeShareSliderChanged() {
        if (_tree_share_slider_is_being_set) {
            return;
        }
        final int pct = _tree_share_slider.getValue();
        _tree_share_label.setText("Tree share: " + pct + "%"); // live feedback while dragging
        if (_tree_share_slider.getValueIsAdjusting()) {
            return; // defer the (re)layout until the drag settles
        }
        getOptions().setTreeWidthShare(pct / 100.0);
        // The whole horizontal division changes, so this is a full relayout, not a repaint: the label reach, the
        // alignment window, the annotation columns and the scrollable width all follow from it.
        displayedPhylogenyMightHaveChanged(true);
    }

    /** Test hook: the "Tree share" slider (percent of the width the tree keeps). */
    javax.swing.JSlider treeShareSliderForTest() {
        return _tree_share_slider;
    }

    /** Syncs the tree-share slider + label to the current Options value (Settings, Reset to Defaults, a new tab). */
    void updateTreeShareSlider() {
        if ((_tree_share_slider == null) || (getOptions() == null)) {
            return;
        }
        final int pct = treeSharePercent(getOptions().getTreeWidthShare());
        _tree_share_slider_is_being_set = true;
        try {
            if (_tree_share_slider.getValue() != pct) {
                _tree_share_slider.setValue(pct);
            }
        }
        finally {
            _tree_share_slider_is_being_set = false;
        }
        // A share is a MINIMUM, so on a tree with only short labels beside it the tree already has more than even the
        // largest share would guarantee, and every position of the slider draws the identical figure. Say so, rather
        // than leaving the user to drag a live-looking control and conclude the feature is broken.
        final TreePanel tp = (getMainPanel() == null) ? null : getMainPanel().getCurrentTreePanel();
        final boolean useful = (tp == null) || tp.treeShareCanAffectLayout();
        _tree_share_slider.setEnabled(useful);
        _tree_share_label.setEnabled(useful);
        _tree_share_label.setText("Tree share: " + pct + "%" + (useful ? "" : NO_EFFECT));
    }

    /** Test hook: whether the tree-share slider is live for the tree on screen. */
    boolean isTreeShareSliderEnabledForTest() {
        return (_tree_share_slider != null) && _tree_share_slider.isEnabled();
    }

    JLabel treeShareLabelForTest() {
        return _tree_share_label;
    }

    /** Test hook: the tree-share slider's current percentage (-1 when there is no slider). */
    int treeSharePercentForTest() {
        return (_tree_share_slider == null) ? -1 : _tree_share_slider.getValue();
    }

    /** Test hook: drive the slider the way a user drag would, firing the real listener. */
    void setTreeSharePercentForTest(final int pct) {
        if (_tree_share_slider != null) {
            _tree_share_slider.setValue(pct);
        }
    }

    private static String nodeSizeLabelText(final int size) {
        return "Node size: " + size;
    }

    /** For tests: drive the node-size slider as a user would (fires the change listener). */
    void setNodeSizeSliderValue(final int v) {
        if (_node_size_slider != null) {
            _node_size_slider.setValue(v);
        }
    }

    /** For tests: the current node-size slider value (-1 if the slider is not built). */
    int getNodeSizeSliderValue() {
        return (_node_size_slider == null) ? -1 : _node_size_slider.getValue();
    }

    /** For tests: the current slider value (-1 if the slider is not built). */
    /** The size the font slider applied last while it was being dragged; -1 once the drag has ended. */
    private int _font_size_applied_in_drag = -1;
    private int _font_size_applies = 0;

    /** The longest one step of a font-slider drag may take, layout and paint, for the tree to keep following. */
    static final int FONT_DRAG_STEP_LIMIT_MS = 150;
    /** The most tips the tree shown may have for a font-slider drag to be followed at all. */
    static final int FONT_DRAG_MAX_TIPS = 20000;
    private int _font_drag_max_tips = FONT_DRAG_MAX_TIPS;

    private boolean fontDragTreeTooLarge() {
        final TreePanel tp = getMainPanel().getCurrentTreePanel();
        return (tp != null) && (tp.getPhylogeny() != null) && (tp.getPhylogeny().getNumberOfExternalNodes() > _font_drag_max_tips);
    }

    /** Test hook: the tip bound of the font-slider drag (0 or less = the shipped one). */
    void setFontDragMaxTipsForTest(final int tips) {
        _font_drag_max_tips = (tips > 0) ? tips : FONT_DRAG_MAX_TIPS;
    }

    int fontDragMaxTipsForTest() {
        return _font_drag_max_tips;
    }

    /** Counts the drags (each release starts a new one), so a timing that comes in late is not held against the next. */
    private int _font_drag = 0;
    /** A step of the drag under way took too long: the tree waits for the release. */
    private boolean _font_drag_waits = false;
    /** The clock the steps are timed by, in nanoseconds. */
    private java.util.function.LongSupplier _font_step_clock = System::nanoTime;

    /** Test hooks: the clock the drag's steps are timed by, and whether the drag under way waits for its release. */
    void setFontStepClockForTest(final java.util.function.LongSupplier clock) {
        _font_step_clock = (clock != null) ? clock : System::nanoTime;
    }

    boolean fontDragWaitsForTest() {
        return _font_drag_waits;
    }

    /** Test hooks: the font slider itself, and how often it has applied a size. */
    JSlider fontSizeSliderForTest() {
        return _font_size_slider;
    }

    int fontSizeAppliesForTest() {
        return _font_size_applies;
    }

    int getFontSizeSliderValue() {
        return (_font_size_slider == null) ? -1 : _font_size_slider.getValue();
    }

    /** For tests: the property refs offered in the "Color by" dropdown (excluding the "None" entry). */
    java.util.List<String> colorByPropertyRefs() {
        final java.util.List<String> refs = new java.util.ArrayList<>();
        if (_color_by_property_cb != null) {
            for (int i = 0; i < _color_by_property_cb.getItemCount(); ++i) {
                final String item = _color_by_property_cb.getItemAt(i);
                if (!COLOR_BY_PROPERTY_NONE.equals(item)) {
                    refs.add(item);
                }
            }
        }
        return refs;
    }

    /** For tests: the "Size by" dropdown's selected item as a string ("None" when off / not built). */
    String getSizeByPropertySelection() {
        if (_size_by_property_cb == null) {
            return COLOR_BY_PROPERTY_NONE;
        }
        final Object sel = _size_by_property_cb.getSelectedItem();
        return (sel == null) ? COLOR_BY_PROPERTY_NONE : sel.toString();
    }

    /** For tests: move the slider (fires the change listener, so it applies the size like a user drag-release). */
    void setFontSizeSliderValue(final int value) {
        if (_font_size_slider != null) {
            _font_size_slider.setValue(value);
        }
    }

    void addCheckbox(final DisplayOption which, final String title) {
        nextRowGap(CHECKBOX_GAP); // pack the display checkboxes tightly together
        final JPanel ch_panel = new JPanel(new BorderLayout(0, 0));
        switch (which) {
            case DISPLAY_INTERNAL_DATA:
                _display_internal_data = new JCheckBox(title);
                _display_internal_data.setToolTipText("Show the labels of internal nodes");
                addJCheckBox(_display_internal_data, ch_panel);
                add(ch_panel);
                break;
            case DISPLAY_EXTERNAL_DATA:
                _display_external_data = new JCheckBox(title);
                _display_external_data.setToolTipText("Show the labels of external nodes (tips)");
                addJCheckBox(_display_external_data, ch_panel);
                add(ch_panel);
                break;
            case SHOW_NODE_NAMES:
                _show_node_names = new JCheckBox(title);
                _show_node_names.setToolTipText(
                        "Show each node's own name: the tip label on external nodes, and any label carried by an internal node");
                addJCheckBox(_show_node_names, ch_panel);
                add(ch_panel);
                break;
            case SHORTEN_LABELS:
                _shorten_labels_cb = new JCheckBox(title);
                _shorten_labels_cb.setToolTipText(
                        "Shorten over-long node names (e.g. full UniProt/NCBI descriptions) for display, in every layout; the prefix nearly every tip shares is dropped, then the first and last eight characters are kept. Node names only, and the names themselves are not changed. A long scientific name is shortened by \"Abbreviate Scientific Taxonomic Names\" instead, and a label a circular or unrooted layout cuts with an ellipsis comes back with a lower Tree share or a zoom.");
                addJCheckBox(_shorten_labels_cb, ch_panel);
                add(ch_panel);
                break;
            case SHOW_TAXONOMY_SCIENTIFIC_NAMES:
                _show_taxo_scientific_names = new JCheckBox(title);
                _show_taxo_scientific_names.setToolTipText(
                        "Show the scientific name (drawn in italics, as a species name is written)");
                addJCheckBox(_show_taxo_scientific_names, ch_panel);
                add(ch_panel);
                break;
            case SHOW_TAXONOMY_COMMON_NAMES:
                _show_taxo_common_names = new JCheckBox(title);
                _show_taxo_common_names.setToolTipText(
                        "Show the common name where a node carries one");
                addJCheckBox(_show_taxo_common_names, ch_panel);
                add(ch_panel);
                break;
            case SHOW_TAX_CODE:
                _show_taxo_code = new JCheckBox(title);
                _show_taxo_code.setToolTipText(
                        "Show the taxonomy CODE (the short mnemonic, e.g. HUMAN) where a node carries one");
                addJCheckBox(_show_taxo_code, ch_panel);
                add(ch_panel);
                break;
            case SHOW_TAX_RANK:
                _show_taxo_rank = new JCheckBox(title);
                _show_taxo_rank.setToolTipText(
                        "Show the taxonomic rank (species, genus, family, ...) where a node carries one");
                addJCheckBox(_show_taxo_rank, ch_panel);
                add(ch_panel);
                break;
            case WRITE_CONFIDENCE_VALUES:
                _write_confidence = new JCheckBox(title);
                _write_confidence.setToolTipText(
                        "Write the branch-support values along the branches. On a crowded tree \"Auto-hide Labels\" drops the ones that would lie across another number, across a tip label or, in the circular and unrooted layouts, across another branch; zoom in and they come back");
                addJCheckBox(getWriteConfidenceCb(), ch_panel);
                add(ch_panel);
                break;
            case WRITE_EVENTS:
                _show_events = new JCheckBox(title);
                _show_events.setToolTipText(
                        "Mark the inferred duplication / speciation events on internal nodes");
                addJCheckBox(getShowEventsCb(), ch_panel);
                add(ch_panel);
                break;
            case USE_STYLE:
                _use_visual_styles_cb = new JCheckBox(title);
                getUseVisualStylesCb()
                        .setToolTipText("Use the visual styles (node colors, fonts) and branch colors the tree carries");
                addJCheckBox(getUseVisualStylesCb(), ch_panel);
                add(ch_panel);
                break;
            case WIDTH_BRANCHES:
                _width_branches = new JCheckBox(title);
                _width_branches.setToolTipText("Use the branch widths the tree carries");
                addJCheckBox(_width_branches, ch_panel);
                add(ch_panel);
                break;
            case WRITE_BRANCH_LENGTH_VALUES:
                _write_branch_length_values = new JCheckBox(title);
                _write_branch_length_values.setToolTipText(
                        "Write the numeric branch length along each branch. On a crowded tree \"Auto-hide Labels\" drops the ones that would lie across another number, across a tip label or, in the circular and unrooted layouts, across another branch; zoom in and they come back");
                addJCheckBox(_write_branch_length_values, ch_panel);
                add(ch_panel);
                break;
            case SHOW_DOMAIN_ARCHITECTURES:
                _show_domain_architectures = new JCheckBox(title);
                _show_domain_architectures.setToolTipText(
                        "Draw each tip's protein-domain architecture as a track beside the tree. Use the two buttons under Domain Architectures to set the track's width, and hover a domain to read it");
                addJCheckBox(_show_domain_architectures, ch_panel);
                add(ch_panel);
                break;
            case SHOW_MSA:
                _show_msa_cb = new JCheckBox(title);
                _show_msa_cb.setToolTipText(
                        "Draw the aligned sequences the tips carry as a column of coloured residues beside the tree "
                                + "(rectangular root-left only). Column width, the conservation track and its measure "
                                + "are in Settings > Overlays");
                addJCheckBox(_show_msa_cb, ch_panel);
                add(ch_panel);
                break;
            case COLOR_BRANCHES:
                _color_branches_cb = new JCheckBox(title);
                _color_branches_cb.setToolTipText(
                        "Paint a branch in the \"Color by\" color of what it leads to: its node's own value, else the "
                                + "one value everything below it shares. A clade of mixed values, or one holding a "
                                + "tip without a value, keeps the default color. While it is on, the tree's own "
                                + "branch colors are not shown; Colorize Subtrees, once applied, paints the branches "
                                + "instead");
                addJCheckBox(_color_branches_cb, ch_panel);
                add(ch_panel);
                break;
            case SHOW_BRANCH_EVENTS:
                _show_branch_events_cb = new JCheckBox(title);
                _show_branch_events_cb.setToolTipText(
                        "Write the events each branch states, such as mutations, along the branch: the first three, "
                                + "then how many more. On a crowded tree \"Auto-hide Labels\" drops the ones that "
                                + "would lie across a label, a number or another branch's events. Hover a node to "
                                + "read up to ten; a tree with branch events is not re-rooted");
                addJCheckBox(_show_branch_events_cb, ch_panel);
                add(ch_panel);
                break;
            case SHOW_GENES:
                _show_genes_cb = new JCheckBox(title);
                _show_genes_cb.setToolTipText(
                        "Draw the genome region each tip carries as a row of gene arrows beside the tree, coloured by "
                                + "gene family and lined up on a shared anchor gene. Hover a gene to read it; the "
                                + "anchor, the gene names and the track's width are in Settings > Layout");
                addJCheckBox(_show_genes_cb, ch_panel);
                add(ch_panel);
                break;
            case SHOW_SEQ_NAMES:
                _show_seq_names = new JCheckBox(title);
                _show_seq_names.setToolTipText(
                        "Show the name of the molecular sequence attached to a node");
                addJCheckBox(_show_seq_names, ch_panel);
                add(ch_panel);
                break;
            case SHOW_GENE_NAMES:
                _show_gene_names = new JCheckBox(title);
                _show_gene_names.setToolTipText(
                        "Show the gene name of the molecular sequence attached to a node");
                addJCheckBox(_show_gene_names, ch_panel);
                add(ch_panel);
                break;
            case SHOW_SEQ_SYMBOLS:
                _show_seq_symbols = new JCheckBox(title);
                _show_seq_symbols.setToolTipText(
                        "Show the symbol of the molecular sequence attached to a node");
                addJCheckBox(_show_seq_symbols, ch_panel);
                add(ch_panel);
                break;
            case SHOW_SEQUENCE_ACC:
                _show_sequence_acc = new JCheckBox(title);
                _show_sequence_acc.setToolTipText(
                        "Show the sequence accession (its source and value, e.g. UniProt P12345) where a node carries one");
                addJCheckBox(_show_sequence_acc, ch_panel);
                add(ch_panel);
                break;
            case DYNAMICALLY_HIDE_DATA:
                _dynamically_hide_data = new JCheckBox(title);
                getDynamicallyHideData().setToolTipText(
                        "Hide what would be drawn across something else: tip labels on rows too close to read "
                                + "(circular and unrooted: a tip or clade label across one already drawn; a search "
                                + "hit's label is always drawn), support and branch-length numbers across another "
                                + "number or a label (circular and unrooted: across another branch too), in the "
                                + "rectangular layouts an internal node's or a clade bar's or bracket's name across "
                                + "another of its kind, and support symbols on rows closer than the symbol. "
                                + "Zoom in and they come back; switch this off to draw everything");
                addJCheckBox(getDynamicallyHideData(), ch_panel);
                add(ch_panel);
                break;
            case NODE_DATA_POPUP:
                _node_desc_popup_cb = new JCheckBox(title);
                getNodeDescPopupCb().setToolTipText("Show a card of basic node data while the pointer is on a node");
                addJCheckBox(getNodeDescPopupCb(), ch_panel);
                add(ch_panel);
                break;
            case SHOW_PROPERTIES:
                _show_properties_cb = new JCheckBox(title);
                _show_properties_cb.setToolTipText(
                        "Show the metadata a node carries (its phyloXML properties: the ref and its value)");
                addJCheckBox(_show_properties_cb, ch_panel);
                add(ch_panel);
                break;
            default:
                throw new RuntimeException("unknown checkbox: " + which);
        }
        _checkbox_panels.put(which, ch_panel);
    }// addCheckbox

    void addJButton(final JButton jb, final JPanel p) {
        jb.setFocusPainted(false);
        p.add(jb);
        jb.addActionListener(this);
    }

    void addJCheckBox(final JCheckBox jcb, final JPanel p) {
        jcb.setFocusPainted(false);
        jcb.setMargin(new Insets(0, 0, 0, 0)); // trim vertical padding so the checkboxes pack tightly
        p.add(jcb, "Center");
        jcb.addActionListener(this);
    }

    void addJTextField(final JTextField tf, final JPanel p) {
        p.add(tf);
        tf.addActionListener(this);
    }

    void deactivateButtonsToReturnToSuperTree() {
        _return_to_whole_tree.setEnabled(false);
        _return_to_super_tree.setEnabled(false);
    }

    void deactivateButtonToUncollapseAll() {
        _uncollapse_all.setEnabled(false);
    }

    /**
     * Shows only the "Display Data" checkboxes whose data is actually present somewhere in the whole
     * loaded tree, and collapses the rest. The presence scan is cached by tree identity, so pure
     * navigation (same tree) reuses it; pass {@code force_rescan == true} after the tree's data may
     * have changed (load, tab switch, node/annotation edit, add/remove node). Node Name is never
     * gated here -- it is always shown.
     */
    void updateDataCheckboxVisibility(final boolean force_rescan) {
        if ((_mainpanel == null) || (_mainpanel.getCurrentPhylogeny() == null)
                || _mainpanel.getCurrentPhylogeny().isEmpty()) {
            return;
        }
        final Phylogeny phy = _mainpanel.getCurrentPhylogeny();
        final Set<DisplayOption> prev_presence = _data_presence;
        if (force_rescan || (phy != _data_presence_for) || (_data_presence == null)) {
            _data_presence = AptxUtil.scanForDataPresence(phy);
            _data_presence_for = phy;
        }
        boolean changed = false;
        for (final DisplayOption which : DATA_GATED_CHECKBOXES) {
            final JPanel p = _checkbox_panels.get(which);
            if (p != null) {
                final boolean vis = _data_presence.contains(which);
                if (p.isVisible() != vis) {
                    p.setVisible(vis);
                    changed = true;
                }
            }
        }
        if (changed) {
            revalidate();
            repaint();
        }
        // Tailor the search field selectors to this tree, but force the (O(n)) rebuild ONLY when the tree's set of
        // present data types actually CHANGED -- i.e. an in-place data edit added/removed a field (Extract Data from
        // Labels, a node-data edit; Import forces its own rebuild). A structural/display event (collapse, prune, swap,
        // reorder, a display-checkbox toggle) keeps the same data-presence set, so it takes the identity-guarded
        // rebuildSearchFields(false) path and pays nothing; a NEW tree still rebuilds via that method's phy-identity
        // guard. This keeps the frequent structural/display events off the extra full-tree availableFields scan.
        final boolean presence_changed = !java.util.Objects.equals(prev_presence, _data_presence);
        rebuildSearchFields(presence_changed);
    }

    // For tests: whether the "Display Data" checkbox row for the given option constant is showing.
    boolean isDisplayDataCheckboxVisible(final DisplayOption which) {
        final JPanel p = _checkbox_panels.get(which);
        return (p != null) && p.isVisible();
    }

    /** Re-seeds the always-visible control-panel controls that hold their OWN state (the theme toggle; the two search
     *  modifier checkboxes; the per-box field/mode selectors) from the current Configuration/Options, for Reset to
     *  Defaults. Without this they stay stale after a reset -- and worse, the search checkboxes write their state
     *  back to Options on the next click, which would silently clobber the reset. Uses setSelected (fires no
     *  ActionListener) for the checkboxes; the combos are re-seeded under the _search_controls_adjusting guard so
     *  their ActionListeners don't launch a search mid-reset. */
    void resyncFromOptions() {
        updateThemeToggle();
        syncLayoutButtons();
        // the two Display-Data checkboxes are per-tab state shown in a shared widget: after a reset the tabs are
        // back on, so the widget has to say so too. Leaving it stale would not just look wrong -- the next
        // push (which writes BOTH values from the widget) would put the stale "off" straight back on the tab.
        reseedDisplayDataFromCurrentTab();
        final Options o = getOptions();
        if ( o != null ) {
            if ( _search_case_sensitive_cb != null ) {
                _search_case_sensitive_cb.setSelected( o.isSearchCaseSensitive() );
            }
            if ( _search_inverse_cb != null ) {
                _search_inverse_cb.setSelected( o.isInverseSearchResult() );
            }
            if ( _search_only_matches_cb != null ) {
                _search_only_matches_cb.setSelected( o.isShowOnlyMatches() );
            }
        }
        _search_controls_adjusting = true;
        try {
            // clear the remember-last state so the reset really returns to the defaults (Any text / contains / =)
            _last_field_label_0 = null;
            _last_field_label_1 = null;
            _last_string_mode_0 = SearchMode.CONTAINS;
            _last_string_mode_1 = SearchMode.CONTAINS;
            _last_numeric_mode_0 = SearchMode.EQ;
            _last_numeric_mode_1 = SearchMode.EQ;
            if ( ( _search_field_0 != null ) && ( _search_field_0.getItemCount() > 0 ) ) {
                _search_field_0.setSelectedIndex( 0 ); // "Any text field"
            }
            if ( ( _search_field_1 != null ) && ( _search_field_1.getItemCount() > 0 ) ) {
                _search_field_1.setSelectedIndex( 0 );
            }
            // Any text is a string field, so make sure the mode combos hold the string set, then default them to
            // "contains" and hide the range fields.
            reconcileModeCombo( true );
            reconcileModeCombo( false );
            if ( ( _search_mode_0 != null ) && ( _search_mode_0.getItemCount() > 0 ) ) {
                _search_mode_0.setSelectedIndex( 0 );
            }
            if ( ( _search_mode_1 != null ) && ( _search_mode_1.getItemCount() > 0 ) ) {
                _search_mode_1.setSelectedIndex( 0 );
            }
            updateRangeFieldVisibility( true );
            updateRangeFieldVisibility( false );
            if ( _search_range_tf_0 != null ) {
                _search_range_tf_0.setText( "" );
            }
            if ( _search_range_tf_1 != null ) {
                _search_range_tf_1.setText( "" );
            }
            if ( _search_combine_combo != null ) {
                _search_combine_combo.setSelectedIndex( 0 ); // back to independent
            }
            _search_was_combined = false;
        }
        finally {
            _search_controls_adjusting = false;
        }
        updateCombineControlVisibility();
        syncDateFilter();
        updateNodeSizeSlider(); // Reset to Defaults restored the node size: show it
        updateTreeShareSlider(); // ...and the tree's share of the width
    }

    /** Resets the "Color by" property dropdown to None (for Reset to Defaults). The per-tab coloring state is
     *  cleared separately on each TreePanel; this just brings the shared dropdown back in line for the shown tab. */
    void setColorByPropertySelectionToNone() {
        if ( _color_by_property_cb != null ) {
            _color_by_property_cb.setSelectedItem( COLOR_BY_PROPERTY_NONE );
        }
    }

    void displayedPhylogenyMightHaveChanged(final boolean recalc_longest_ext_node_info) {
        finishSmoothMove();
        refreshDisplayed(recalc_longest_ext_node_info, true);
    }

    /**
     * The VIEW moved -- a zoom, a radial rotation, the overview made larger or smaller -- and nothing else: the tree,
     * its data and what is collapsed are as they were. Refreshes what follows the view (the scroll extent, the
     * overview, the scale bar, the sliders, the repaint) and leaves alone what the tree alone yields: the Color-by
     * scheme (and with it the tip colours a paint remembers), the size scale and the pies, the annotation columns, the
     * longest distance to the root, the depth, whether anything is collapsed. Each of those is a pass over the whole
     * tree, and one wheel notch on 250,000 tips spent 1.1 s re-deriving them (2026-12-15). Every zoom path calls this:
     * the wheel, the zoom keys and buttons, the radial rotation, the overview's size keys (ViewRefreshTest).
     */
    void displayedViewChanged() {
        refreshDisplayed(false, false);
    }

    private void refreshDisplayed(final boolean recalc_longest_ext_node_info, final boolean tree_may_have_changed) {
        if ((_mainpanel != null)
                && ((_mainpanel.getCurrentPhylogeny() != null) && !_mainpanel.getCurrentPhylogeny().isEmpty())) {
            // FIRST, before anything measures the tree: copy the Display checkboxes onto the tab, because the tab's
            // copy is what the paint -- and therefore the label-width measurement below -- reads.
            //
            // A click on a Display checkbox lands here with the widget already flipped but the tab still holding the
            // OLD value. Measuring first and pushing afterwards reserved the label width for the state the user just
            // left: turning "Node Name" ON reserved for names OFF, so the labels were drawn wider than their
            // reservation and ran into the alignment; turning it OFF reserved for names ON and left a large gap.
            pushDisplayDataToCurrentTab();
            if (recalc_longest_ext_node_info) {
                _mainpanel.getCurrentTreePanel().initNodeData();
                _mainpanel.getCurrentTreePanel().calculateLongestExtNodeInfo();
                // The label/track reach just changed, and that reach IS the panel's width -- so the scrollable
                // extent has to follow it. Without this the content grows inside an unchanged canvas and simply
                // runs off the right edge with nothing to scroll to (the "+" domain zoom widened the domain track
                // and the view never grew). Idempotent: it derives the extent from the layout, not from the
                // current preferred size, so it cannot drift the way feeding an extent back into
                // calcParametersForPainting does.
                _mainpanel.getCurrentTreePanel().resetPreferredSize();
            }
            updateDataCheckboxVisibility(recalc_longest_ext_node_info);
            if (getOptions().isShowOverview()) {
                _mainpanel.getCurrentTreePanel().updateOvSizes();
            }
            if (tree_may_have_changed) {
                _mainpanel.getCurrentTreePanel().recalculateMaxDistanceToRoot();
                _mainpanel.getCurrentTreePanel().rebuildPropertyDisplays();
                _mainpanel.getCurrentTreePanel().rebuildAnnotationColumns();
            }
            setVisibilityOfDomainStrucureControls();
            updateDomainStructureEvaluethresholdDisplay();
            if (tree_may_have_changed) {
                _mainpanel.getCurrentTreePanel().updateButtonToUncollapseAll();
            }
            _mainpanel.getCurrentTreePanel().calculateScaleDistance();
            if (tree_may_have_changed) {
                _mainpanel.getCurrentTreePanel().calcMaxDepth();
            }
            _mainpanel.adjustJScrollPane();
            _mainpanel.getCurrentTreePanel().repaint();
            // _mainpanel.getCurrentTreePanel().setUpUrtFactor();
            updateFontSizeSlider(); // keep the slider in sync with keyboard/wheel nudges and the font dialog
        updateNodeSizeSlider(); // ...and the node-size slider with Settings / Reset to Defaults
        updateTreeShareSlider();
            // Safety net for the "k / N" navigator: a tree edit (prune/delete-subtree) can drop found nodes without
            // touching the found-set objects, so the setFoundNodes0/1 chokepoint would miss the shrunk count.
            updateSearchHitNavigation();
        }
    }

    Configuration getConfiguration() {
        return _configuration;
    }

    TreePanel getCurrentTreePanel() {
        return getMainPanel().getCurrentTreePanel();
    }

    MainPanel getMainPanel() {
        return _mainpanel;
    }

    Options getOptions() {
        return getMainPanel().getOptions();
    }

    JLabel getSearchFoundCountsLabel0() {
        return _search_found_label_0;
    }

    JLabel getSearchFoundCountsLabel1() {
        return _search_found_label_1;
    }

    JButton getSearchResetButton0() {
        return _search_reset_button_0;
    }

    JButton getSearchResetButton1() {
        return _search_reset_button_1;
    }

    JTextField getSearchTextField0() {
        return _search_tf_0;
    }

    JTextField getSearchTextField1() {
        return _search_tf_1;
    }

    Map<String, Color> getSpeciesColors() {
        return _species_colors;
    }

    boolean isDrawPhylogram() {
        final Options.PHYLOGENY_DISPLAY_TYPE t = getTreeDisplayType(getMainPanel().getCurrentTabIndex());
        return ((t == Options.PHYLOGENY_DISPLAY_TYPE.ALIGNED_PHYLOGRAM)
                || (t == Options.PHYLOGENY_DISPLAY_TYPE.UNALIGNED_PHYLOGRAM));
    }

    boolean isDynamicallyHideData() {
        return ((getDynamicallyHideData() != null) && getDynamicallyHideData().isSelected());
    }

    boolean isEvents() {
        return ((getShowEventsCb() != null) && getShowEventsCb().isSelected());
    }

    boolean isNodeDescPopup() {
        return ((getNodeDescPopupCb() != null) && getNodeDescPopupCb().isSelected());
    }

    boolean isShowConfidenceValues() {
        return ((getWriteConfidenceCb() != null) && getWriteConfidenceCb().isSelected());
    }

    boolean isShowDomainArchitectures() {
        return ((_show_domain_architectures != null) && _show_domain_architectures.isSelected());
    }

    /** After the gene track's width changed: the rectangular tree is re-fitted to the width (the track is a column of
     *  it), a radial one whole (the track is part of the ring). */
    void fitWidthForTrack() {
        final TreePanel tp = getCurrentTreePanel();
        if (tp == null) {
            return;
        }
        if (tp.isRadialLayout()) {
            showWhole();
        } else {
            fitWidth();
        }
        tp.repaint();
    }

    /** Whether the shared "Branch Events" checkbox is on -- what the CURRENT tab shows. */
    boolean isShowBranchEvents() {
        return ((_show_branch_events_cb != null) && _show_branch_events_cb.isSelected());
    }

    /** Whether the shared "Genome Regions" checkbox is on -- what the CURRENT tab shows. */
    boolean isShowGenes() {
        return ((_show_genes_cb != null) && _show_genes_cb.isSelected());
    }

    /** Whether the shared "Sequence Alignment" checkbox is on -- i.e. what the CURRENT tab shows. The paint reads
     *  the tab's own copy ({@link TreePanel#isShowMsa()}), which is what lets two tabs differ. */
    boolean isShowMsa() {
        return ((_show_msa_cb != null) && _show_msa_cb.isSelected());
    }

    /** After a d+ / d- press: a rectangular layout re-reserves the tracks' column; a radial layout has no column to
     *  reserve, but the fit must take the new track length into account, so it is refitted (JS parity). */
    private void afterDomainWidthStep() {
        if (isRadialLayout()) {
            showWhole();
        } else {
            displayedPhylogenyMightHaveChanged(true);
        }
    }

    /** Test hook: the "+" button that widens the domain track, so a test can drive the real click. */
    JButton zoomInDomainButtonForTest() {
        return _zoom_in_domain_structure;
    }

    /** Test hook: the "-" button that narrows the domain track. */
    JButton zoomOutDomainButtonForTest() {
        return _zoom_out_domain_structure;
    }

    /** Test hook: the widget behind a display option, so a test can drive a REAL user click (flip it, then fire
     *  actionPerformed) instead of the programmatic setCheckbox -- the two take different paths. */
    JCheckBox checkboxForTest(final DisplayOption which) {
        return checkboxFor(which);
    }

    /** Test hook: whether the "Display Data" ROW for {@code which} is currently shown -- i.e. whether the loaded
     *  tree carries the data that makes the checkbox worth offering at all (see updateDataCheckboxVisibility). A
     *  hidden row is not the same as an unchecked box: the checkbox itself never becomes invisible, its wrapper does. */
    boolean isCheckboxRowVisibleForTest(final DisplayOption which) {
        final JPanel p = _checkbox_panels.get(which);
        return (p != null) && p.isVisible();
    }

    /** Test hook: force the "Show Domain Architectures" checkbox on/off. */
    void setShowDomainArchitecturesForTest(final boolean selected) {
        if (_show_domain_architectures != null) {
            _show_domain_architectures.setSelected(selected);
        }
        pushDisplayDataToCurrentTab(); // the paint reads the tab's copy; the widget alone changes nothing
    }

    void setShowExternalDataForTest(final boolean selected) {
        setShowExternalData(selected);
    }

    /**
     * Gives a text field its own Undo/Redo (Cmd/Ctrl-Z, Cmd/Ctrl-Shift-Z) bound at WHEN_FOCUSED scope, so
     * those keystrokes edit the field's text instead of falling through to the tree-level Undo menu
     * accelerator -- which would otherwise revert the tree while the user is typing a search query.
     */
    private static void installTextUndo(final JTextField tf) {
        final UndoManager um = new UndoManager();
        tf.getDocument().addUndoableEditListener(um);
        final int shortcut = Toolkit.getDefaultToolkit().getMenuShortcutKeyMaskEx();
        tf.getInputMap().put(KeyStroke.getKeyStroke(KeyEvent.VK_Z, shortcut), "text-undo");
        tf.getInputMap().put(KeyStroke.getKeyStroke(KeyEvent.VK_Z, shortcut | InputEvent.SHIFT_DOWN_MASK),
                "text-redo");
        tf.getActionMap().put("text-undo", new AbstractAction() {

            @Override
            public void actionPerformed(final ActionEvent e) {
                if (um.canUndo()) {
                    um.undo();
                }
            }
        });
        tf.getActionMap().put("text-redo", new AbstractAction() {

            @Override
            public void actionPerformed(final ActionEvent e) {
                if (um.canRedo()) {
                    um.redo();
                }
            }
        });
    }

    // On load, open the domain architectures at this fraction of the viewport width (the widest architecture), so
    // they read at a useful size out of the box instead of a fixed ~90px. The user's domain zoom (+/-) scales from here.
    // A fifth, as Archaeopteryx.js (DOMAIN_WIDTH_VIEWPORT_FRACTION; Christian, 2026-12-25: was a quarter). The gene
    // track keeps its quarter (GeneTrack.WIDTH_VIEWPORT_FRACTION).
    private static final double INITIAL_DOMAIN_WIDTH_SCREEN_FRACTION = 0.2;

    /**
     * A freshly loaded tree with domain architectures: switch the "Domain Architectures" display on (most users never
     * find the checkbox), at the initial width, and fit the tree -- now wider because of the domain rows -- to the
     * screen. {@code may_switch_to_radial_labels} false when the tree's saved figure names a label direction, which
     * then stands.
     */
    void showDomainArchitecturesFitted(final boolean may_switch_to_radial_labels) {
        if ((_show_domain_architectures != null) && _show_domain_architectures.isVisible()) {
            // onto the tab as well as the widget: the paint reads the tab's copy
            setCheckbox(DisplayOption.SHOW_DOMAIN_ARCHITECTURES, true);
            fitInitialDomainWidth();
            final MainFrame mf = getMainFrame();
            if ((mf != null) && may_switch_to_radial_labels) {
                // a tree that opens in a radial layout (persisted graphics type): auto-enable "Radial Labels" so its
                // domains show right away (they are suppressed under horizontal labels)
                mf.enableRadialLabelsIfDomainsInRadialLayout();
            }
            fitWidth(); // re-fit the (now wider) tree horizontally so the domains show; keep vertical zoom
        }
    }

    /**
     * A freshly loaded tree's domain-track width, a fraction of the window -- set whether or not the track is on, so a
     * track its saved figure keeps off starts at this width when it is ticked (the checkbox only re-fits the tree).
     * Set for THIS tree regardless of whether the checkbox was already selected by a previously-open domain tree:
     * {@code _domain_structure_width} is per-TreePanel and a freshly loaded tree has no user domain zoom to clobber.
     * (Called only from the per-load property scan, never on a manual checkbox toggle, so it cannot reset the width
     * out from under a user who is zooming domains.)
     */
    void fitInitialDomainWidth() {
        final TreePanel tp = getCurrentTreePanel();
        if ((tp != null) && (getMainPanel() != null)) {
            tp.fitDomainWidthToScreen(INITIAL_DOMAIN_WIDTH_SCREEN_FRACTION, getMainPanel().getSizeOfViewport().width);
        }
    }

    boolean isShowGeneNames() {
        return ((_show_gene_names != null) && _show_gene_names.isSelected());
    }

    /**
     * Turns the CURRENT TAB's internal-node labels on/off. The checkbox is one shared widget per window, so the
     * value it carries lives on the TreePanel: writing it here sets this tab only, and {@link #tabChanged()}
     * re-seeds the widget from whichever tab becomes current. Without that, opening a demo that wants internal
     * labels off silently turned them off for every tree already open.
     */
    void setShowInternalData(final boolean show) {
        if (_display_internal_data != null) {
            _display_internal_data.setSelected(show);
        }
        pushDisplayDataToCurrentTab();
    }

    void setShowExternalData(final boolean show) {
        if (_display_external_data != null) {
            _display_external_data.setSelected(show);
        }
        pushDisplayDataToCurrentTab();
    }

    /** The reverse of {@link #pushDisplayDataToCurrentTab}: shows the incoming tab's own values in the shared
     *  checkboxes on a tab switch. */
    void reseedDisplayDataFromCurrentTab() {
        final TreePanel tp = (getMainPanel() == null) ? null : getMainPanel().getCurrentTreePanel();
        if (tp == null) {
            return;
        }
        if (_display_internal_data != null) {
            _display_internal_data.setSelected(tp.isShowInternalDataForThisTab());
        }
        if (_display_external_data != null) {
            _display_external_data.setSelected(tp.isShowExternalDataForThisTab());
        }
        // ...and the rest of the Display checkboxes. A tab that already has an opinion SHOWS it; a tab that does
        // not yet (a freshly opened one) ADOPTS what the widgets currently say, so every tab ends up with a
        // definite state instead of silently tracking whatever the last-used widgets happened to be.
        for (final DisplayOption opt : DisplayOption.values()) {
            if ((opt == DisplayOption.DISPLAY_INTERNAL_DATA) || (opt == DisplayOption.DISPLAY_EXTERNAL_DATA)) {
                continue; // handled above, and they push back to the tab themselves
            }
            if (opt == DisplayOption.DISPLAY_AS_PHYLOGRAM) {
                continue; // see the note in pushDisplayDataToCurrentTab: it is a THREE-way choice, not a toggle
            }
            if (tp.hasOwnDisplayState(opt)) {
                setCheckboxWidget(opt, tp.shows(opt));
            }
            else {
                tp.setShows(opt, currentValueOf(opt));
            }
        }
    }

    /** {@link #setCheckbox} without its per-tab side effects -- used while RE-SEEDING from a tab, where pushing
     *  back to that same tab would be circular. Goes through {@link #checkboxFor}, so which widget an option reads
     *  from and which one it writes to are one and the same by construction. */
    private void setCheckboxWidget(final DisplayOption which, final boolean state) {
        if (which == DisplayOption.DISPLAY_AS_PHYLOGRAM) {
            if (getDisplayAsUnalignedPhylogramRb() != null) {
                getDisplayAsUnalignedPhylogramRb().setSelected(state);
                getDisplayAsAlignedPhylogramRb().setSelected(!state);
                getDisplayAsCladogramRb().setSelected(!state);
            }
            return;
        }
        final JCheckBox cb = checkboxFor(which);
        if (cb != null) {
            cb.setSelected(state);
        }
    }

    /** Copies the two Display-Data checkboxes onto the current tab, which is where the paint reads them from. */
    void pushDisplayDataToCurrentTab() {
        final TreePanel tp = (getMainPanel() == null) ? null : getMainPanel().getCurrentTreePanel();
        if (tp != null) {
            tp.setShowInternalDataForThisTab(isShowInternalData());
            tp.setShowExternalDataForThisTab(isShowExternalData());
            // ...and every other Display option, so the tab owns the whole figure rather than just two toggles.
            // DISPLAY_AS_PHYLOGRAM is deliberately NOT one of them: it is a THREE-way radio choice (unaligned
            // phylogram / aligned phylogram / cladogram), and squeezing it through a boolean turns "aligned" into
            // "cladogram" on the way back. It keeps its own per-tab representation.
            for (final DisplayOption opt : DisplayOption.values()) {
                if (opt != DisplayOption.DISPLAY_AS_PHYLOGRAM) {
                    tp.setShows(opt, currentValueOf(opt));
                }
            }
        }
    }

    /** The checkbox state (what the CURRENT tab shows); the paint reads the tab's own copy. */
    boolean isShowInternalData() {
        return ((_display_internal_data == null) || _display_internal_data.isSelected());
    }

    boolean isShowExternalData() {
        return ((_display_external_data == null) || _display_external_data.isSelected());
    }

    boolean isShowNodeNames() {
        return ((_show_node_names != null) && _show_node_names.isSelected());
    }

    boolean isShortenLabels() {
        return ((_shorten_labels_cb != null) && _shorten_labels_cb.isSelected());
    }

    boolean isShowSeqNames() {
        return ((_show_seq_names != null) && _show_seq_names.isSelected());
    }

    boolean isShowSeqSymbols() {
        return ((_show_seq_symbols != null) && _show_seq_symbols.isSelected());
    }

    boolean isShowSequenceAcc() {
        return ((_show_sequence_acc != null) && _show_sequence_acc.isSelected());
    }

    boolean isShowTaxonomyCode() {
        return ((_show_taxo_code != null) && _show_taxo_code.isSelected());
    }

    boolean isShowTaxonomyRank() {
        return ((_show_taxo_rank != null) && _show_taxo_rank.isSelected());
    }

    boolean isShowTaxonomyCommonNames() {
        return ((_show_taxo_common_names != null) && _show_taxo_common_names.isSelected());
    }

    boolean isShowTaxonomyScientificNames() {
        return ((_show_taxo_scientific_names != null) && _show_taxo_scientific_names.isSelected());
    }

    boolean isUseVisualStyles() {
        return (((getUseVisualStylesCb() != null) && getUseVisualStylesCb().isSelected())
                || ((getUseVisualStylesCb() == null) && _color_branches));
    }

    boolean isWidthBranches() {
        return ((_width_branches != null) && _width_branches.isSelected());
    }

    boolean isWriteBranchLengthValues() {
        return ((_write_branch_length_values != null) && _write_branch_length_values.isSelected());
    }

    void phylogenyAdded(final Configuration configuration) {
        if (configuration.isDrawAsPhylogram()) {
            getTreeDisplayTypes().add(Options.PHYLOGENY_DISPLAY_TYPE.UNALIGNED_PHYLOGRAM);
        } else {
            getTreeDisplayTypes().add(Options.PHYLOGENY_DISPLAY_TYPE.CLADOGRAM);
        }
    }

    void phylogenyRemoved(final int index) {
        getTreeDisplayTypes().remove(index);
    }

    void search0() {
        runSearchBox(true);
    }

    void search1() {
        runSearchBox(false);
    }

    /**
     * Runs a search box, honouring the "Combine A & B" mode. When it is AND/OR and BOTH boxes carry a query, the two
     * boxes are combined into a SINGLE found set (A &cap; B / A &cup; B) in found-set 0; otherwise the two boxes search
     * INDEPENDENTLY (the default A/B dual-highlight). Leaving combine mode (a box cleared, or the mode set back to
     * independent) re-runs BOTH boxes independently so their separate highlights are restored.
     */
    private void runSearchBox(final boolean box_a) {
        final MainPanel main_panel = getMainPanel();
        final Phylogeny tree = main_panel.getCurrentPhylogeny();
        if ((tree == null) || tree.isEmpty()) {
            return;
        }
        // a search looks at every tip of the view, the ones Show Only Matches holds back too
        final TreePanel tp = main_panel.getCurrentTreePanel();
        final TipFilter was = (tp != null) ? tp.liftTipFilterForSearch() : null;
        if (combineActive()) {
            runCombinedSearch(tree);
            _search_was_combined = true;
        } else if (_search_was_combined) {
            _search_was_combined = false;
            independentSearch(true);  // restore BOTH boxes' own found sets (the combined result had cleared box B)
            independentSearch(false);
        } else {
            independentSearch(box_a);
        }
        if (tp != null) {
            narrowToSearches(tp, was, false);
        }
        updateCombineControlVisibility();
        updateSearchFieldValidity(box_a);
        syncDateFilter(); // a range typed into Search B, a cleared box: the sliders follow
        repaintTreeAfterSearch(); // light: only the highlight changed (no full layout recalc)
    }

    // ---- The date sliders -------------------------------------------------------------------
    // Offered where the tree has a NUMERIC date field: a metadata field whose local name is num_date (an Auspice or
    // TreeTime tree: a decimal year), with two or more different values on the tips. They are a hand on the search,
    // not a filter of their own: a move sets Search B to a range of that field and turns Show Only Matches on.
    // As archaeopteryx.js (setupDateFilter, syncDateFilter, dateSliderMoved, applyDateFilter).
    static final int                                DATE_SLIDER_STEPS = 1000;
    private static final java.util.regex.Pattern    DATE_FIELD        = java.util.regex.Pattern
            .compile("(^|:)num_date$", java.util.regex.Pattern.CASE_INSENSITIVE);
    private JPanel            _date_filter_panel;
    private JLabel            _date_filter_readout;
    private JSlider           _date_from_slider;
    private JSlider           _date_to_slider;
    private SearchField       _date_filter_field;   // null: no sliders for the tree shown
    private double            _date_filter_min;
    private double            _date_filter_max;
    private boolean           _date_sliders_being_set;
    private javax.swing.Timer _date_filter_timer;

    private void setupDateFilter() {
        _date_filter_panel = new JPanel();
        _date_filter_panel.setLayout(new javax.swing.BoxLayout(_date_filter_panel, javax.swing.BoxLayout.Y_AXIS));
        _date_filter_panel.setBackground(getBackground());
        final JLabel header = new JLabel("Dates:");
        bold(header);
        header.setAlignmentX(Component.LEFT_ALIGNMENT);
        _date_filter_readout = new JLabel(" ");
        _date_filter_readout.setAlignmentX(Component.LEFT_ALIGNMENT);
        _date_filter_readout.setToolTipText("Dates: the days the From and To sliders stand on");
        _date_from_slider = makeDateSlider(true);
        _date_to_slider = makeDateSlider(false);
        _date_filter_panel.add(header);
        _date_filter_panel.add(_date_filter_readout);
        _date_filter_panel.add(dateSliderRow("From", _date_from_slider));
        _date_filter_panel.add(dateSliderRow("To", _date_to_slider));
        _date_filter_panel.setVisible(false);
        nextRowGap(TIGHT_GAP);
        add(_date_filter_panel);
    }

    private JSlider makeDateSlider(final boolean from) {
        final JSlider s = new JSlider(0, DATE_SLIDER_STEPS, from ? 0 : DATE_SLIDER_STEPS);
        s.setToolTipText((from ? "From: show only the tips dated on or after this day."
                : "To: show only the tips dated on or before this day.")
                + " Sets Search B to a range of the tree's date field and turns Show Only Matches on");
        s.setPreferredSize(new Dimension(10, s.getPreferredSize().height));
        s.setBackground(getBackground());
        s.setFocusable(false);
        s.addChangeListener(e -> {
            if (!_date_sliders_being_set) {
                dateSliderMoved(from, !s.getValueIsAdjusting());
            }
        });
        return s;
    }

    private JPanel dateSliderRow(final String name, final JSlider slider) {
        final JPanel row = new JPanel(new BorderLayout(4, 0));
        row.setBackground(getBackground());
        row.setAlignmentX(Component.LEFT_ALIGNMENT);
        final JLabel l = new JLabel(name);
        l.setPreferredSize(new Dimension(Math.max(l.getPreferredSize().width, new JLabel("From").getPreferredSize().width),
                l.getPreferredSize().height));
        row.add(l, BorderLayout.WEST);
        row.add(slider, BorderLayout.CENTER);
        return row;
    }

    /** The date field of the tree shown (among its search {@code fields}) and the range of its tips' dates; the
     *  sliders are shown where there is one and the tips are not all on one date. */
    private void refreshDateFilter(final Phylogeny phy, final TreePanel tp, final List<SearchField> fields) {
        if (_date_filter_panel == null) {
            return;
        }
        SearchField found = null;
        for (final SearchField f : fields) {
            if (f.isNumeric() && (f.kind() == SearchField.Kind.PROPERTY) && DATE_FIELD.matcher(f.label()).find()) {
                found = f;
                break;
            }
        }
        double lo = Double.POSITIVE_INFINITY;
        double hi = Double.NEGATIVE_INFINITY;
        if ((found != null) && (phy != null) && !phy.isEmpty() && (tp != null)) {
            final SearchField field = found;
            // (every tip, also those Show Only Matches holds back)
            final double[] range = tp.readWholeTree(() -> {
                final double[] r = { Double.POSITIVE_INFINITY, Double.NEGATIVE_INFINITY };
                for (final PhylogenyNodeIterator it = phy.iteratorPreorder(); it.hasNext(); ) {
                    final PhylogenyNode n = it.next();
                    if (n.isExternal()) {
                        for (final double v : field.numericValues(n)) {
                            if (!Double.isNaN(v) && !Double.isInfinite(v)) {
                                r[0] = Math.min(r[0], v);
                                r[1] = Math.max(r[1], v);
                            }
                        }
                    }
                }
                return r;
            });
            lo = range[0];
            hi = range[1];
        }
        final boolean offered = (found != null) && (hi > lo);
        _date_filter_field = offered ? found : null;
        _date_filter_min = lo;
        _date_filter_max = hi;
        if (_date_filter_panel.isVisible() != offered) {
            _date_filter_panel.setVisible(offered);
            revalidate();
            repaint();
        }
        syncDateFilter();
    }

    private double dateOfStep(final int step) {
        return _date_filter_min + (((_date_filter_max - _date_filter_min) * step) / DATE_SLIDER_STEPS);
    }

    /** The range Search B asks of the date field, as { low, high }; null when it asks something else. */
    private double[] dateRangeAsked() {
        if ((_date_filter_field == null) || (_search_field_1 == null)) {
            return null;
        }
        final SearchField f = (SearchField) _search_field_1.getSelectedItem();
        if ((f == null) || !f.label().equals(_date_filter_field.label())
                || (_search_mode_1.getSelectedItem() != SearchMode.RANGE)) {
            return null;
        }
        final Double lo = SearchMatcher.parseFiniteDouble(_search_tf_1.getText().trim());
        final Double hi = SearchMatcher.parseFiniteDouble(_search_range_tf_1.getText().trim());
        return ((lo == null) || (hi == null)) ? null : new double[] { lo, hi };
    }

    /** The steps the sliders stand on for what Search B asks: the first step at or after the lower bound, the last at
     *  or before the upper (the sliders' own range is half a step wider than its handles); the whole range when
     *  Search B asks no date range. */
    private int[] dateStepsAsked() {
        final double[] asked = dateRangeAsked();
        if (asked == null) {
            return new int[] { 0, DATE_SLIDER_STEPS };
        }
        final double span = _date_filter_max - _date_filter_min;
        final int from = (int) Math.max(0, Math.min(DATE_SLIDER_STEPS,
                Math.ceil((((asked[0] - _date_filter_min) / span) * DATE_SLIDER_STEPS) - 1e-6)));
        final int to = (int) Math.max(0, Math.min(DATE_SLIDER_STEPS,
                Math.floor((((asked[1] - _date_filter_min) / span) * DATE_SLIDER_STEPS) + 1e-6)));
        return new int[] { from, Math.max(from, to) };
    }

    private void showDateReadout(final int from, final int to) {
        _date_filter_readout.setText(decimalYearToIsoDate(dateOfStep(from)) + " to " + decimalYearToIsoDate(dateOfStep(to)));
    }

    /** The sliders from the search: after every search, so a range typed into Search B and a cleared box move them.
     *  Not while one is being dragged. */
    void syncDateFilter() {
        if ((_date_filter_field == null) || (_date_from_slider == null)
                || _date_from_slider.getValueIsAdjusting() || _date_to_slider.getValueIsAdjusting()) {
            return;
        }
        final int[] steps = dateStepsAsked();
        _date_sliders_being_set = true;
        try {
            _date_from_slider.setValue(steps[0]);
            _date_to_slider.setValue(steps[1]);
        }
        finally {
            _date_sliders_being_set = false;
        }
        showDateReadout(steps[0], steps[1]);
    }

    /** A slider was moved: the other gives way so that From never passes To; the search follows shortly after the last
     *  move, and at once on release. */
    private void dateSliderMoved(final boolean from_moved, final boolean now) {
        if (_date_filter_field == null) {
            return;
        }
        int from = _date_from_slider.getValue();
        int to = _date_to_slider.getValue();
        if (from > to) {
            _date_sliders_being_set = true;
            try {
                if (from_moved) {
                    to = from;
                    _date_to_slider.setValue(to);
                } else {
                    from = to;
                    _date_from_slider.setValue(from);
                }
            }
            finally {
                _date_sliders_being_set = false;
            }
        }
        showDateReadout(from, to);
        if (_date_filter_timer != null) {
            _date_filter_timer.stop();
            _date_filter_timer = null;
        }
        final int f = from;
        final int t = to;
        if (now) {
            applyDateFilter(f, t);
        } else {
            _date_filter_timer = new javax.swing.Timer(200, e -> applyDateFilter(f, t));
            _date_filter_timer.setRepeats(false);
            _date_filter_timer.start();
        }
    }

    private void applyDateFilter(final int from, final int to) {
        if (_date_filter_field == null) {
            return;
        }
        final int[] asked = dateStepsAsked();
        if ((asked[0] == from) && (asked[1] == to)) {
            return; // what Search B asks already (a press on a knob that moves nothing fires a change too)
        }
        if ((from <= 0) && (to >= DATE_SLIDER_STEPS)) {
            // the whole range: nothing to ask. Search B is cleared only when it is the sliders' own
            if (dateRangeAsked() != null) {
                _search_tf_1.setText("");
                _search_range_tf_1.setText("");
                reRunSearches();
            }
            return;
        }
        // half a step wider than the handles: a tip dated exactly at a handle is in
        final double pad = (_date_filter_max - _date_filter_min) / DATE_SLIDER_STEPS / 2;
        if (setSearchBox(false, _date_filter_field.label(), SearchMode.RANGE, sixDecimals(dateOfStep(from) - pad),
                sixDecimals(dateOfStep(to) + pad))) {
            showOnlyBySearch(false);
        }
    }

    /** A number as JavaScript's {@code String(+x.toFixed(6))} writes it: six decimals, half up, no trailing zeros. */
    static String sixDecimals(final double x) {
        java.math.BigDecimal d = new java.math.BigDecimal(x).setScale(6, java.math.RoundingMode.HALF_UP);
        if (d.signum() == 0) {
            return "0";
        }
        d = d.stripTrailingZeros();
        return d.toPlainString();
    }

    /** A decimal year as the day it falls on, {@code yyyy-mm-dd}: forester.js {@code decimalYearToIsoDate}. */
    static String decimalYearToIsoDate(final double y) {
        final int year = (int) Math.floor(y);
        final int len = yearLength(year);
        int doy = Math.min(len, (int) Math.floor((y - year) * len) + 1);
        int month = 1;
        while ((month < 12) && (doy > monthLength(year, month))) {
            doy -= monthLength(year, month);
            ++month;
        }
        return ((year < 0) ? "-" : "") + String.format(java.util.Locale.ROOT, "%04d-%02d-%02d", Math.abs(year), month, doy);
    }

    private static int yearLength(final int y) {
        return ((((y % 4) == 0) && ((y % 100) != 0)) || ((y % 400) == 0)) ? 366 : 365;
    }

    private static int monthLength(final int y, final int m) {
        if (m == 2) {
            return (yearLength(y) == 366) ? 29 : 28;
        }
        return ((m == 4) || (m == 6) || (m == 9) || (m == 11)) ? 30 : 31;
    }

    /** Test hooks: a search box's field and mode, as "label | mode label"; its upper bound; the Combine setting. */
    String searchBoxForTest(final boolean box_a) {
        return ((SearchField) (box_a ? _search_field_0 : _search_field_1).getSelectedItem()).label() + " | "
                + ((SearchMode) (box_a ? _search_mode_0 : _search_mode_1).getSelectedItem()).label();
    }

    String rangeHighForTest(final boolean box_a) {
        return (box_a ? _search_range_tf_0 : _search_range_tf_1).getText();
    }

    int searchCombineIndexForTest() {
        return combineModeIndex();
    }

    /** Test hooks: the date sliders. */
    boolean isDateFilterOfferedForTest() {
        return (_date_filter_field != null) && _date_filter_panel.isVisible();
    }

    JSlider dateSliderForTest(final boolean from) {
        return from ? _date_from_slider : _date_to_slider;
    }

    String dateReadoutForTest() {
        return _date_filter_readout.getText();
    }

    /**
     * Show Only Matches: narrows {@code tp}'s tree, WHOLE as it is handed in, to the tips its searches speak for
     * ({@link SearchTips}) and the tips selected by hand or by a tool (the found tips). Two boxes: the tips both
     * speak for under "A AND B", else the tips either does. Under Inverse the tips among a box's hits alone count.
     * Switched off, or with nothing asked, every tip is shown.
     */
    void narrowToSearches(final TreePanel tp, final TipFilter was, final boolean after_work) {
        final Phylogeny tree = tp.getPhylogeny();
        if (!isShowOnlyMatches() || (tree == null) || tree.isEmpty()) {
            tp.setTipFilterAsk(null);
            tp.showOnlyTips(null, false, was, after_work);
            syncTipsShownTreeButton();
            return;
        }
        final Set<PhylogenyNode> a = tipsSpokenFor(true, tree);
        final Set<PhylogenyNode> b = tipsSpokenFor(false, tree);
        Set<PhylogenyNode> tips = null;
        if ((a != null) && (b != null)) {
            tips = a;
            if (combineModeIndex() == 1) {
                tips.retainAll(b);
            } else {
                tips.addAll(b);
            }
        } else if (a != null) {
            tips = a;
        } else if (b != null) {
            tips = b;
        }
        // (the searches alone: a node selected by hand is highlighted, and holds no tip back)
        tp.setTipFilterAsk((tips != null) ? searchStateForFigure() : null);
        tp.showOnlyTips(tips, tips != null, was, after_work);
        syncTipsShownTreeButton();
    }

    /** The tips one search box speaks for; null where the box asks nothing. */
    private Set<PhylogenyNode> tipsSpokenFor(final boolean box_a, final Phylogeny tree) {
        final JTextField tf = box_a ? _search_tf_0 : _search_tf_1;
        if ((tf == null) || ForesterUtil.isEmptyTrimmed(tf.getText())) {
            return null;
        }
        final SearchField f = (SearchField) (box_a ? _search_field_0 : _search_field_1).getSelectedItem();
        final SearchMode m = (SearchMode) (box_a ? _search_mode_0 : _search_mode_1).getSelectedItem();
        final String range = (box_a ? _search_range_tf_0 : _search_range_tf_1).getText();
        final boolean case_sensitive = (_search_case_sensitive_cb != null) && _search_case_sensitive_cb.isSelected();
        final SearchTips.Query q = SearchTips.Query.of(f, m, tf.getText().trim(), range, case_sensitive);
        if (q == null) {
            return null;
        }
        if ((_search_inverse_cb != null) && _search_inverse_cb.isSelected()) {
            final Set<Long> hits = rawFoundSet(box_a, tree);
            final Set<PhylogenyNode> tips = java.util.Collections
                    .newSetFromMap(new java.util.IdentityHashMap<PhylogenyNode, Boolean>());
            for (final PhylogenyNodeIterator it = tree.iteratorPreorder(); it.hasNext(); ) {
                final PhylogenyNode n = it.next();
                if (n.isExternal() && hits.contains(n.getId())) {
                    tips.add(n);
                }
            }
            return tips;
        }
        return SearchTips.tips(tree, q);
    }

    /** The search field of the metadata field {@code ref}, as the field selectors offer it for this tree; else null. */
    SearchField searchFieldForProperty(final String ref) {
        if ((_search_field_0 == null) || (ref == null)) {
            return null;
        }
        for (int i = 0; i < _search_field_0.getItemCount(); ++i) {
            final SearchField f = _search_field_0.getItemAt(i);
            if ((f.kind() == SearchField.Kind.PROPERTY) && ref.equals(f.label())) {
                return f;
            }
        }
        return null;
    }

    /**
     * Sets one search box as a hand on the search sets it (a legend row's count, the date sliders): the field by its
     * label, the mode and the value(s). No search runs. False, and nothing changed, where the field is not offered.
     */
    boolean setSearchBox(final boolean box_a, final String field_label, final SearchMode mode, final String value,
                         final String value2) {
        final JComboBox<SearchField> fc = box_a ? _search_field_0 : _search_field_1;
        final JComboBox<SearchMode> mc = box_a ? _search_mode_0 : _search_mode_1;
        if ((fc == null) || (mc == null)) {
            return false;
        }
        int index = -1;
        for (int i = 0; i < fc.getItemCount(); ++i) {
            if (fc.getItemAt(i).label().equals(field_label)) {
                index = i;
                break;
            }
        }
        if ((index < 0) || (fc.getItemAt(index).isNumeric() != mode.isNumeric())) {
            return false;
        }
        dismissAutocomplete(box_a);
        final boolean was_adjusting = _search_controls_adjusting;
        _search_controls_adjusting = true;
        try {
            fc.setSelectedIndex(index);
            reconcileModeCombo(box_a);
            mc.setSelectedItem(mode);
            updateRangeFieldVisibility(box_a);
        }
        finally {
            _search_controls_adjusting = was_adjusting;
        }
        if (box_a) {
            _last_field_label_0 = field_label;
        } else {
            _last_field_label_1 = field_label;
        }
        (box_a ? _search_tf_0 : _search_tf_1).setText((value == null) ? "" : value);
        (box_a ? _search_range_tf_0 : _search_range_tf_1).setText((value2 == null) ? "" : value2);
        return true;
    }

    /** Whether a search box asks something that can match: not empty, a number on a numeric field, a regular
     *  expression that compiles. */
    private boolean searchBoxCanMatch(final boolean box_a) {
        final JTextField tf = box_a ? _search_tf_0 : _search_tf_1;
        if ((tf == null) || ForesterUtil.isEmptyTrimmed(tf.getText())) {
            return false;
        }
        return !isSearchQueryInvalid((SearchField) (box_a ? _search_field_0 : _search_field_1).getSelectedItem(),
                (SearchMode) (box_a ? _search_mode_0 : _search_mode_1).getSelectedItem(), tf.getText());
    }

    /**
     * What a legend row's click and the date sliders share once their search box is set: they SHOW ONLY what they
     * name. So Inverse is unticked (it would show the opposite), and where the other box asks something that can
     * match the two narrow each other: Combine goes to "A AND B" from either other setting. An empty other box, or
     * one that cannot match, leaves Combine as it was. archaeopteryx.js {@code showOnlyBySearch}.
     */
    void showOnlyBySearch(final boolean own_box_a) {
        _search_inverse_cb.setSelected(false);
        if ((_search_combine_combo != null) && (combineModeIndex() != 1) && searchBoxCanMatch(!own_box_a)) {
            final boolean was_adjusting = _search_controls_adjusting;
            _search_controls_adjusting = true;
            try {
                _search_combine_combo.setSelectedIndex(1);
            }
            finally {
                _search_controls_adjusting = was_adjusting;
            }
        }
        _search_only_matches_cb.setSelected(true);
        searchOptionChanged(); // writes the options and runs the searches
    }

    private static final String[] COMBINE_WORDS = { "independent", "and", "or" };

    /** The searches as a figure keeps them: { box A, box B, combine, match case, inverse }; a box is
     *  {@code label~MODE~value~value2} ('%' and '~' inside a part as %25 and %7E), empty where it asks nothing. */
    String[] searchStateForFigure() {
        return new String[] { boxForFigure(true), boxForFigure(false), COMBINE_WORDS[Math.max(0, combineModeIndex())],
                Boolean.toString(_search_case_sensitive_cb.isSelected()),
                Boolean.toString(_search_inverse_cb.isSelected()) };
    }

    private String boxForFigure(final boolean box_a) {
        final JTextField tf = box_a ? _search_tf_0 : _search_tf_1;
        final SearchField f = (SearchField) (box_a ? _search_field_0 : _search_field_1).getSelectedItem();
        final SearchMode m = (SearchMode) (box_a ? _search_mode_0 : _search_mode_1).getSelectedItem();
        if ((tf == null) || (f == null) || (m == null) || ForesterUtil.isEmptyTrimmed(tf.getText())) {
            return "";
        }
        final String high = (m == SearchMode.RANGE) ? (box_a ? _search_range_tf_0 : _search_range_tf_1).getText() : "";
        return figurePart(f.label()) + "~" + m.name() + "~" + figurePart(tf.getText().trim()) + "~"
                + figurePart(high.trim());
    }

    private static String figurePart(final String s) {
        return s.replace("%", "%25").replace("~", "%7E");
    }

    static String figurePartBack(final String s) {
        return s.replace("%7E", "~").replace("%25", "%");
    }

    /**
     * A saved figure's Show Only Matches: its searches into the two boxes (a box it does not name, or whose field
     * this tree does not offer, is emptied), Match Case, Inverse and Combine as saved, the switch on, and the
     * searches run. For the tab in front.
     */
    void applyFigureSearch(final String a, final String b, final String combine, final boolean match_case,
                           final boolean inverse) {
        if ((_search_field_0 == null) || (_search_only_matches_cb == null)) {
            return;
        }
        rebuildSearchFields(false); // the field selectors are this tree's
        boxFromFigure(true, a);
        boxFromFigure(false, b);
        _search_case_sensitive_cb.setSelected(match_case);
        _search_inverse_cb.setSelected(inverse);
        if (_search_combine_combo != null) {
            final boolean was_adjusting = _search_controls_adjusting;
            _search_controls_adjusting = true;
            try {
                _search_combine_combo.setSelectedIndex(Math.max(0, java.util.Arrays.asList(COMBINE_WORDS).indexOf(combine)));
            }
            finally {
                _search_controls_adjusting = was_adjusting;
            }
        }
        _search_only_matches_cb.setSelected(true); // (as saved: the figure names it)
        searchOptionChanged(); // writes the options and runs the searches
    }

    private void boxFromFigure(final boolean box_a, final String saved) {
        final String[] p = (saved == null) ? new String[0] : saved.split("~", -1);
        SearchMode mode = null;
        if (p.length == 4) {
            try {
                mode = SearchMode.valueOf(p[1]);
            }
            catch (final IllegalArgumentException e) {
                // a mode this version does not know: a figure is a request, not a contract
            }
        }
        if ((mode == null) || !setSearchBox(box_a, figurePartBack(p[0]), mode, figurePartBack(p[2]), figurePartBack(p[3]))) {
            (box_a ? _search_tf_0 : _search_tf_1).setText("");
            (box_a ? _search_range_tf_0 : _search_range_tf_1).setText("");
        }
    }

    /** Whether Show Only Matches is ticked. */
    boolean isShowOnlyMatches() {
        return (_search_only_matches_cb != null) && _search_only_matches_cb.isSelected();
    }

    /** Ticks or unticks Show Only Matches as a click does. */
    void setShowOnlyMatches(final boolean on) {
        if ((_search_only_matches_cb != null) && (_search_only_matches_cb.isSelected() != on)) {
            _search_only_matches_cb.setSelected(on);
            searchOptionChanged();
        }
    }

    /** The independent (single-box) search: compute the box's own found set from its field/mode/value -- the default,
     *  dual-highlight behaviour. */
    private void independentSearch(final boolean box_a) {
        final MainPanel main_panel = getMainPanel();
        final Phylogeny tree = main_panel.getCurrentPhylogeny();
        if ((tree == null) || tree.isEmpty()) {
            return;
        }
        String query = (box_a ? getSearchTextField0() : getSearchTextField1()).getText();
        if (query != null) {
            query = query.trim();
        }
        if (!ForesterUtil.isEmpty(query)) {
            if (box_a) {
                search0(main_panel, tree, query);
            } else {
                search1(main_panel, tree, query);
            }
        } else {
            final JLabel lbl = box_a ? getSearchFoundCountsLabel0() : getSearchFoundCountsLabel1();
            final JButton btn = box_a ? getSearchResetButton0() : getSearchResetButton1();
            lbl.setVisible(false);
            btn.setEnabled(false);
            btn.setVisible(false);
            if (box_a) {
                searchReset0();
            } else {
                searchReset1();
            }
        }
    }

    /** The combine selection: 0 = independent (default) / 1 = AND (A &cap; B) / 2 = OR (A &cup; B). */
    private int combineModeIndex() {
        return (_search_combine_combo == null) ? 0 : _search_combine_combo.getSelectedIndex();
    }

    /** Whether BOTH search boxes currently hold a non-blank query. */
    private boolean bothQueriesActive() {
        return (_search_tf_0 != null) && (_search_tf_1 != null)
                && !ForesterUtil.isEmptyTrimmed(_search_tf_0.getText())
                && !ForesterUtil.isEmptyTrimmed(_search_tf_1.getText());
    }

    /** Whether the two boxes should be COMBINED into one found set: a non-independent mode AND both boxes have a query. */
    private boolean combineActive() {
        return (combineModeIndex() > 0) && bothQueriesActive();
    }

    /** A description of the active combine mode for the menu-bar counter ("A AND B" / "A OR B"), or null when the two
     *  boxes are independent -- so the counter labels a combined result correctly instead of misreporting it as "A". */
    String searchCombineDescription() {
        return combineActive() ? ((combineModeIndex() == 1) ? "A AND B" : "A OR B") : null;
    }

    /** Re-runs BOTH search boxes (after a display or shared-option change). In combine mode a single search0() already
     *  recomputes the combined A&cap;B/A&cup;B for both boxes, so search1() is skipped -- otherwise the full combined
     *  search would run twice. */
    /** After Undo or Redo with Show Only Matches on: the searches again, on the tree that came. */
    void searchAgainForTipFilter() {
        reRunSearches();
    }

    private void reRunSearches() {
        search0();
        if (!combineActive()) {
            search1();
        }
    }

    /** Shows the "Combine A & B" control only when both boxes have a query (adaptive -- zero panel space for the
     *  common single-search case, like the step-through navigator). */
    private void updateCombineControlVisibility() {
        if (_search_combine_panel == null) {
            return;
        }
        final boolean show = bothQueriesActive();
        if (_search_combine_panel.isVisible() != show) {
            _search_combine_panel.setVisible(show);
            revalidate();
            repaint();
        }
    }

    /** The raw found set of one box (its own field/mode/value + the ',' OR / '+' AND / Inverse handling), WITHOUT
     *  installing it on the panel -- used to combine the two boxes. */
    private Set<Long> rawFoundSet(final boolean box_a, final Phylogeny tree) {
        final String q = (box_a ? _search_tf_0 : _search_tf_1).getText();
        if (ForesterUtil.isEmptyTrimmed(q)) {
            return new HashSet<>();
        }
        final SearchField f = (SearchField) (box_a ? _search_field_0 : _search_field_1).getSelectedItem();
        final SearchMode m = (SearchMode) (box_a ? _search_mode_0 : _search_mode_1).getSelectedItem();
        final String range = (box_a ? _search_range_tf_0 : _search_range_tf_1).getText();
        final Set<Long> r = runSearch(tree, f, m, q.trim(), range);
        return (r == null) ? new HashSet<>() : r;
    }

    /** Runs the combined A/B search: A &cap; B (AND) or A &cup; B (OR), placing the single result in found-set 0
     *  (found-set 1 cleared) so the highlight, count, step-through, the menu-bar counter and export all reflect it. */
    private void runCombinedSearch(final Phylogeny tree) {
        final TreePanel tp = getMainPanel().getCurrentTreePanel();
        if (tp == null) {
            return;
        }
        final Set<Long> combined = new HashSet<>(rawFoundSet(true, tree));
        if (combineModeIndex() == 1) {
            combined.retainAll(rawFoundSet(false, tree)); // AND
        } else {
            combined.addAll(rawFoundSet(false, tree));     // OR
        }
        tp.setFoundNodes1(null); // the combined result lives in found-set 0 only
        if (!combined.isEmpty()) {
            tp.setFoundNodes0(combined);
            setSearchFoundCountsOnLabel0(combined.size());
        } else {
            searchReset0();
            setSearchFoundCountsOnLabel0(0);
        }
        getSearchFoundCountsLabel0().setVisible(true);
        getSearchResetButton0().setEnabled(true);
        getSearchResetButton0().setVisible(true);
        // box B's own count / reset are not meaningful while the two boxes are combined into one result
        getSearchFoundCountsLabel1().setVisible(false);
        getSearchResetButton1().setEnabled(false);
        getSearchResetButton1().setVisible(false);
    }

    /** The "Combine A & B" control (independent / AND / OR), hidden until both boxes carry a query. */
    void setupSearchCombine() {
        _search_combine_panel = new JPanel(new BorderLayout(4, 0));
        _search_combine_panel.setBackground(getBackground());
        final JLabel lbl = new JLabel("Combine:");
        _search_combine_combo = new JComboBox<>(new String[] { "independent", "A AND B", "A OR B" });
        _search_combine_combo.setSelectedIndex(0);
        _search_combine_combo.setToolTipText("How to combine the two search boxes: independent A/B highlights, or one "
                + "result set -- A AND B (in both) / A OR B (in either)");
        _search_combine_combo.setPreferredSize(new Dimension(10, _search_combine_combo.getPreferredSize().height));
        _search_combine_combo.addActionListener(e -> {
            if (!_search_controls_adjusting) {
                search0(); // recompute with the new combine mode (routes through runSearchBox)
            }
        });
        _search_combine_panel.add(lbl, BorderLayout.WEST);
        _search_combine_panel.add(_search_combine_combo, BorderLayout.CENTER);
        _search_combine_panel.setVisible(false); // adaptive: shown only when both boxes have a query
        add(_search_combine_panel);
    }

    /** Test hook: set the combine mode (0 independent / 1 AND / 2 OR); fires the real recompute. */
    void setSearchCombineForTest(final int index) {
        if (_search_combine_combo != null) {
            _search_combine_combo.setSelectedIndex(index);
        }
    }

    /** Test hook: whether the adaptive "Combine A & B" control is currently showing. */
    boolean isSearchCombineControlVisibleForTest() {
        return (_search_combine_panel != null) && _search_combine_panel.isVisible();
    }

    /** Test hook: the combine control's laid-out height (0 when hidden/not yet laid out). */
    int searchCombinePanelHeightForTest() {
        return (_search_combine_panel == null) ? 0 : _search_combine_panel.getHeight();
    }

    void searchReset0() {
        if (getMainPanel().getCurrentTreePanel() != null) {
            getMainPanel().getCurrentTreePanel().setFoundNodes0(null);
        }
    }

    void searchReset1() {
        if (getMainPanel().getCurrentTreePanel() != null) {
            getMainPanel().getCurrentTreePanel().setFoundNodes1(null);
        }
    }

    /**
     * The widget behind a {@link DisplayOption} -- THE mapping, so reading an option and writing it can never drift
     * apart (they used to be two switches waiting to disagree). Null when the option has no checkbox: only
     * {@link DisplayOption#DISPLAY_AS_PHYLOGRAM}, which is a three-way radio group, handled by its callers.
     */
    private JCheckBox checkboxFor(final DisplayOption which) {
        switch (which) {
            case DISPLAY_AS_PHYLOGRAM:          return null; // a radio group, not a checkbox
            case DISPLAY_INTERNAL_DATA:         return _display_internal_data;
            case DISPLAY_EXTERNAL_DATA:         return _display_external_data;
            case SHOW_NODE_NAMES:               return _show_node_names;
            case SHORTEN_LABELS:                return _shorten_labels_cb;
            case SHOW_TAXONOMY_SCIENTIFIC_NAMES: return _show_taxo_scientific_names;
            case SHOW_TAXONOMY_COMMON_NAMES:    return _show_taxo_common_names;
            case SHOW_TAX_CODE:                 return _show_taxo_code;
            case SHOW_TAX_RANK:                 return _show_taxo_rank;
            case WRITE_CONFIDENCE_VALUES:       return getWriteConfidenceCb();
            case WRITE_EVENTS:                  return getShowEventsCb();
            case USE_STYLE:                     return getUseVisualStylesCb();
            case WIDTH_BRANCHES:                return _width_branches;
            case SHOW_DOMAIN_ARCHITECTURES:     return _show_domain_architectures;
            case SHOW_MSA:                      return _show_msa_cb;
            case SHOW_GENES:                    return _show_genes_cb;
            case SHOW_BRANCH_EVENTS:            return _show_branch_events_cb;
            case COLOR_BRANCHES:                return _color_branches_cb;
            case WRITE_BRANCH_LENGTH_VALUES:    return _write_branch_length_values;
            case SHOW_SEQ_NAMES:                return _show_seq_names;
            case SHOW_GENE_NAMES:               return _show_gene_names;
            case SHOW_SEQ_SYMBOLS:              return _show_seq_symbols;
            case SHOW_PROPERTIES:               return _show_properties_cb;
            case SHOW_SEQUENCE_ACC:             return _show_sequence_acc;
            case DYNAMICALLY_HIDE_DATA:         return getDynamicallyHideData();
            case NODE_DATA_POPUP:               return getNodeDescPopupCb();
            default:
                throw new IllegalStateException("unhandled display option: " + which);
        }
    }

    /**
     * What the PAINT would currently read for {@code which} -- i.e. the existing {@code isXxx()} reader, not the
     * raw checkbox. They differ in ways that matter: {@link #isUseVisualStyles()} falls back to the branch-colour
     * flag when its checkbox does not exist, and the two Display-Data readers default to TRUE rather than false
     * when theirs are absent. Seeding a tab from this (rather than from the widget) is what makes moving the paint
     * onto the tab's own copy behaviour-preserving.
     */
    boolean currentValueOf(final DisplayOption which) {
        switch (which) {
            case DISPLAY_AS_PHYLOGRAM:           return isDrawPhylogram(); // already per-tab; kept for completeness
            case DISPLAY_INTERNAL_DATA:          return isShowInternalData();
            case DISPLAY_EXTERNAL_DATA:          return isShowExternalData();
            case SHOW_NODE_NAMES:                return isShowNodeNames();
            case SHORTEN_LABELS:                 return isShortenLabels();
            case SHOW_TAXONOMY_SCIENTIFIC_NAMES: return isShowTaxonomyScientificNames();
            case SHOW_TAXONOMY_COMMON_NAMES:     return isShowTaxonomyCommonNames();
            case SHOW_TAX_CODE:                  return isShowTaxonomyCode();
            case SHOW_TAX_RANK:                  return isShowTaxonomyRank();
            case WRITE_CONFIDENCE_VALUES:        return isShowConfidenceValues();
            case WRITE_EVENTS:                   return isEvents();
            case USE_STYLE:                      return isUseVisualStyles();
            case WIDTH_BRANCHES:                 return isWidthBranches();
            case SHOW_DOMAIN_ARCHITECTURES:      return isShowDomainArchitectures();
            case SHOW_MSA:                       return isShowMsa();
            case SHOW_GENES:                     return isShowGenes();
            case SHOW_BRANCH_EVENTS:             return isShowBranchEvents();
            case COLOR_BRANCHES:                 return (_color_branches_cb != null) && _color_branches_cb.isSelected();
            case WRITE_BRANCH_LENGTH_VALUES:     return isWriteBranchLengthValues();
            case SHOW_SEQ_NAMES:                 return isShowSeqNames();
            case SHOW_GENE_NAMES:                return isShowGeneNames();
            case SHOW_SEQ_SYMBOLS:               return isShowSeqSymbols();
            case SHOW_PROPERTIES:                return isShowProperties();
            case SHOW_SEQUENCE_ACC:              return isShowSequenceAcc();
            case DYNAMICALLY_HIDE_DATA:          return isDynamicallyHideData();
            case NODE_DATA_POPUP:                return isNodeDescPopup();
            default:
                throw new IllegalStateException("unhandled display option: " + which);
        }
    }

    /**
     * Whether the widget for {@code which} is currently on -- the mirror of
     * {@link #setCheckbox(DisplayOption, boolean)}, which is what lets the whole set be copied to and from a tab.
     */
    boolean isCheckboxSelected(final DisplayOption which) {
        if (which == DisplayOption.DISPLAY_AS_PHYLOGRAM) {
            return (getDisplayAsUnalignedPhylogramRb() != null) && getDisplayAsUnalignedPhylogramRb().isSelected();
        }
        final JCheckBox cb = checkboxFor(which);
        return (cb != null) && cb.isSelected();
    }

    void setCheckbox(final DisplayOption which, final boolean state) {
        setCheckboxWidget(which, state);
        // The paint reads the TAB's copy, so flipping a widget without telling the tab would change nothing on
        // screen. Every programmatic change goes through here, so this is the one place that has to keep step.
        pushDisplayDataToCurrentTab();
    }


    /**
     * Set this checkbox state. Not all checkboxes have been instantiated
     * depending on the config.
     */
    void setCheckbox(final JCheckBox cb, final boolean state) {
        if (cb != null) {
            cb.setSelected(state);
        }
    }

    void setColorBranches(final boolean color_branches) {
        _color_branches = color_branches;
    }

    void setTreeDisplayType(final Options.PHYLOGENY_DISPLAY_TYPE t) {
        switch (t) {
            case UNALIGNED_PHYLOGRAM:
                getDisplayAsUnalignedPhylogramRb().setSelected(true);
                break;
            case ALIGNED_PHYLOGRAM:
                getDisplayAsAlignedPhylogramRb().setSelected(true);
                break;
            case CLADOGRAM:
                getDisplayAsCladogramRb().setSelected(true);
                break;
        }
        setTreeDisplayType(getMainPanel().getCurrentTabIndex(), t);
        // each radial layout greys one phylogram flavour (setDrawPhylogramEnabled), so a caller that stores the
        // other one there -- a derived tab, a figure -- must not leave a disabled radio selected (a review find,
        // 2026-09-27: the derived tab showed a greyed, selected button with the live one unselected)
        showPhylogramAsDrawn();
    }

    /**
     * Enables/disables the P/A/C row -- {@code b} is "this tree has branch lengths", so all three are live only
     * when there is something for a phylogram to draw.
     * <p>
     * Each radial layout has ONE phylogram flavour it cannot draw, and that button is greyed rather than left to do
     * nothing. UNROOTED cannot align: its tips radiate in every direction, there is no column or ring to carry the
     * labels to, so "A" is dead there and a stored ALIGNED shows as "P". CIRCULAR cannot NOT align: every circular
     * phylogram carries its labels to the outer ring (Christian, 2026-09-27: "no more ugly jagged rings allowed"),
     * so "P" is dead there and a stored UNALIGNED shows as "A" -- greying "A" instead, as this did until
     * 2026-09-27, told the user the opposite of what the ring in front of them showed (Christian's catch;
     * archaeopteryx.js greys the same button). The tab's STORED type is untouched either way, ready for the trip
     * back to a rectangular layout.
     */
    void setDrawPhylogramEnabled(final boolean b) {
        if (getDisplayAsAlignedPhylogramRb() != null && getDisplayAsUnalignedPhylogramRb() != null
                && getDisplayAsCladogramRb() != null) {
            getDisplayAsAlignedPhylogramRb().setEnabled(b && !isUnrootedLayout());
            getDisplayAsUnalignedPhylogramRb().setEnabled(b && !isCircularLayout());
            getDisplayAsCladogramRb().setEnabled(b);
            if (b) {
                showPhylogramAsDrawn();
            }
        }
    }

    void setDynamicHidingIsOn(final boolean is_on) {
        // Status cue: paint the "Dyna Hide" label in the FlatLaf theme accent while hiding is active (FlatLaf
        // resolves $Component.accentColor per the light/dark theme); clearing the STYLE reverts to the default.
        getDynamicallyHideData().putClientProperty(FlatClientProperties.STYLE,
                is_on ? "foreground: $Component.accentColor" : null);
    }

    void setSearchFoundCountsOnLabel0(final int counts) {
        getSearchFoundCountsLabel0().setText("Found: " + counts);
    }

    void setSearchFoundCountsOnLabel1(final int counts) {
        getSearchFoundCountsLabel1().setText("Found: " + counts);
    }

    void setShowEvents(final boolean show_events) {
        if (getShowEventsCb() == null) {
            _show_events = new JCheckBox("");
        }
        getShowEventsCb().setSelected(show_events);
    }

    void setSpeciesColors(final Map<String, Color> species_colors) {
        _species_colors = species_colors;
    }

    /**
     * A "Color by:" dropdown that colors the leaves on the fly by the value of a chosen
     * phyloXML property (e.g. host). It is (re)populated per displayed tree; see
     * {@link #populateColorByPropertyBox()}.
     */
    void setupColorByProperty() {
        final JLabel label = new JLabel("Color by:");
        _color_by_property_cb = new JComboBox<String>();
        _color_by_property_cb.setToolTipText("Color leaves by the value of a metadata field");
        _color_by_property_cb.addItem(COLOR_BY_PROPERTY_NONE);
        // show a friendly property name (no namespace prefix, underscores as spaces,
        // capitalized) in the dropdown -- the underlying ref is unchanged
        _color_by_property_cb.setRenderer(new DefaultListCellRenderer() {
            @Override
            public Component getListCellRendererComponent(final JList<?> list, final Object value, final int index,
                    final boolean is_selected, final boolean has_focus) {
                super.getListCellRendererComponent(list, value, index, is_selected, has_focus);
                if (value instanceof String) {
                    // the candidate's label: two refs whose names coincide both read as their full ref
                    final TreePanel label_tp = (getMainPanel() != null) ? getMainPanel().getCurrentTreePanel() : null;
                    setText((label_tp != null) ? label_tp.visualizationLabel((String) value)
                            : PropertyColorScheme.displayName((String) value));
                }
                return this;
            }
        });
        _color_by_property_cb.addActionListener(this);
        add(label);
        add(_color_by_property_cb);
    }

    /** The "Size by:" dropdown: scale each tip symbol by the value of a chosen NUMERIC phyloXML property (the size
     *  counterpart of "Color by:"). Only numeric refs appear -- see {@link #populateSizeByPropertyBox()}. */
    void setupSizeByProperty() {
        final JLabel label = new JLabel("Size by:");
        _size_by_property_cb = new JComboBox<String>();
        _size_by_property_cb.setToolTipText("Scale the tip symbols by the value of a numeric metadata field");
        _size_by_property_cb.addItem(COLOR_BY_PROPERTY_NONE);
        _size_by_property_cb.setRenderer(new DefaultListCellRenderer() {
            @Override
            public Component getListCellRendererComponent(final JList<?> list, final Object value, final int index,
                    final boolean is_selected, final boolean has_focus) {
                super.getListCellRendererComponent(list, value, index, is_selected, has_focus);
                if (value instanceof String) {
                    // the candidate's label: two refs whose names coincide both read as their full ref
                    final TreePanel label_tp = (getMainPanel() != null) ? getMainPanel().getCurrentTreePanel() : null;
                    setText((label_tp != null) ? label_tp.visualizationLabel((String) value)
                            : PropertyColorScheme.displayName((String) value));
                }
                return this;
            }
        });
        _size_by_property_cb.addActionListener(this);
        add(label);
        add(_size_by_property_cb);
    }

    /** Repopulate the "Size by:" dropdown from the currently displayed tree's NUMERIC properties. */
    void populateSizeByPropertyBox() {
        if (_size_by_property_cb == null) {
            return;
        }
        final TreePanel tp = getMainPanel().getCurrentTreePanel();
        _size_by_property_cb.removeActionListener(this);
        _size_by_property_cb.removeAllItems();
        _size_by_property_cb.addItem(COLOR_BY_PROPERTY_NONE);
        if ((tp != null) && (tp.getPhylogeny() != null)) {
            // the TREE's numeric candidates (a kept one included), never re-decided by the displayed subtree
            for (final PropertyColorScheme.VisCandidate c : tp.getVisualizationCandidates()) {
                if (c._numeric) {
                    _size_by_property_cb.addItem(c._ref);
                }
            }
            _size_by_property_cb.setSelectedItem(
                    (tp.getPropertySizeScale() != null) ? tp.getPropertySizeScale().getRef() : COLOR_BY_PROPERTY_NONE);
        }
        _size_by_property_cb.addActionListener(this);
    }

    /** Resets the "Size by" dropdown to None (for Reset to Defaults); the per-tab scale is cleared on the TreePanel. */
    void setSizeByPropertySelectionToNone() {
        if (_size_by_property_cb != null) {
            _size_by_property_cb.setSelectedItem(COLOR_BY_PROPERTY_NONE);
        }
    }

    /** The "Ancestral pie:" dropdown: draw an ancestral-state pie chart at each node for a chosen BEAST discrete/
     *  geographic trait. Only appears for trees that carry such traits -- see {@link #populateAncestralPieBox()}. */
    void setupAncestralPieProperty() {
        _ancestral_pie_label = new JLabel("Ancestral pie:");
        _ancestral_pie_property_cb = new JComboBox<String>();
        _ancestral_pie_property_cb.setToolTipText(
                "Draw an ancestral-state pie on each internal node for the chosen trait: the slices are that clade's states and their proportions");
        _ancestral_pie_property_cb
                .setToolTipText("Show an ancestral-state pie chart at each node for a discrete/geographic trait");
        _ancestral_pie_property_cb.addItem(COLOR_BY_PROPERTY_NONE);
        _ancestral_pie_property_cb.addActionListener(this);
        add(_ancestral_pie_label);
        add(_ancestral_pie_property_cb);
        // start hidden: no tree is loaded yet, and most trees carry no discrete-trait data (populate reveals it)
        _ancestral_pie_label.setVisible(false);
        _ancestral_pie_property_cb.setVisible(false);
    }

    /** Repopulate the "Ancestral pie:" dropdown from the displayed tree's discrete-trait properties, and show/hide
     *  the whole control (label + combo, so the row collapses) depending on whether the tree has any such trait. */
    void populateAncestralPieBox() {
        if (_ancestral_pie_property_cb == null) {
            return;
        }
        final TreePanel tp = getMainPanel().getCurrentTreePanel();
        _ancestral_pie_property_cb.removeActionListener(this);
        _ancestral_pie_property_cb.removeAllItems();
        _ancestral_pie_property_cb.addItem(COLOR_BY_PROPERTY_NONE);
        boolean has_traits = false;
        if ((tp != null) && (tp.getPhylogeny() != null)) {
            for (final String trait : TreePanelUtil.ancestralStateTraits(tp.getPhylogeny())) {
                _ancestral_pie_property_cb.addItem(trait);
                has_traits = true;
            }
            _ancestral_pie_property_cb.setSelectedItem(
                    (tp.getAncestralPieTrait() != null) ? tp.getAncestralPieTrait() : COLOR_BY_PROPERTY_NONE);
        }
        _ancestral_pie_property_cb.addActionListener(this);
        final boolean changed = _ancestral_pie_label.isVisible() != has_traits;
        _ancestral_pie_label.setVisible(has_traits);
        _ancestral_pie_property_cb.setVisible(has_traits);
        if (changed) {
            revalidate();
            repaint();
        }
    }

    /** Resets the "Ancestral pie" dropdown to None (for Reset to Defaults); the per-tab trait is cleared on the TreePanel. */
    void setAncestralPieSelectionToNone() {
        if (_ancestral_pie_property_cb != null) {
            _ancestral_pie_property_cb.setSelectedItem(COLOR_BY_PROPERTY_NONE);
        }
    }

    /** Test hook: the trait refs currently offered by the "Ancestral pie:" dropdown (excluding the "None" entry). */
    java.util.List<String> ancestralPieTraitRefs() {
        final java.util.List<String> refs = new java.util.ArrayList<>();
        if (_ancestral_pie_property_cb != null) {
            for (int i = 0; i < _ancestral_pie_property_cb.getItemCount(); ++i) {
                final String item = _ancestral_pie_property_cb.getItemAt(i);
                if (!COLOR_BY_PROPERTY_NONE.equals(item)) {
                    refs.add(item);
                }
            }
        }
        return refs;
    }

    /** Test hook: whether the "Ancestral pie:" control (dropdown) is currently visible. */
    boolean isAncestralPieControlVisible() {
        return (_ancestral_pie_property_cb != null) && _ancestral_pie_property_cb.isVisible();
    }

    /** For tests: the "Ancestral pie" dropdown's selected item as a string ("None" when off / not built). */
    String getAncestralPieSelection() {
        if (_ancestral_pie_property_cb == null) {
            return COLOR_BY_PROPERTY_NONE;
        }
        final Object sel = _ancestral_pie_property_cb.getSelectedItem();
        return (sel == null) ? COLOR_BY_PROPERTY_NONE : sel.toString();
    }

    /** The Time | Div segmented toggle: lay a dated tree out by time or by genetic divergence -- a reversible
     *  display mode. Built as two toggle buttons in one exclusive group, matching the P/A/C row directly above it,
     *  because it answers the same question those do. Only appears for a tree that can be laid out both ways --
     *  see {@link #populateBranchLengthsControl()}. */
    void setupBranchLengthsControl() {
        _branch_length_time_tb = new JToggleButton(BranchLengthLayout.MODE.TIME.label());
        _branch_length_div_tb = new JToggleButton(BRANCH_LENGTH_DIV_SHORT);
        final ButtonGroup g = new ButtonGroup();
        g.add(_branch_length_time_tb);
        g.add(_branch_length_div_tb);
        for (final JToggleButton b : new JToggleButton[] { _branch_length_time_tb, _branch_length_div_tb }) {
            // the documented FlatLaf trap: buttons in a narrow column fall below the L&F minimum width and clip
            // their text to "..." unless the margins are trimmed
            b.setMargin(new Insets(2, 1, 2, 1));
            b.addActionListener(this);
        }
        _branch_length_time_tb.setSelected(true);
        _branch_lengths_panel = new JPanel(new GridLayout(1, 2, 0, 0));
        _branch_lengths_panel.add(_branch_length_time_tb);
        _branch_lengths_panel.add(_branch_length_div_tb);
        add(_branch_lengths_panel);
        _branch_lengths_panel.setVisible(false); // revealed by populate only for a tree that carries both
        // The clock plot draws the same two quantities against each other, so it sits under the switch (and where
        // the switch would be, on a divergence tree whose tips alone are dated: the root-to-tip kind); a button of
        // its own because it opens a window and leaves the layout alone (as in Archaeopteryx.js)
        _clock_plot_tb = new JToggleButton(ClockPlotWindow.TITLE);
        _clock_plot_tb.setMargin(new Insets(2, 1, 2, 1));
        describe(_clock_plot_tb, CLOCK_PLOT_TIP);
        _clock_plot_tb.addActionListener(e -> {
            if (getMainPanel().getMainFrame() != null) {
                getMainPanel().getMainFrame().toggleClockPlot();
            }
            populateBranchLengthsControl(); // pressed exactly while the window is open, whatever the click did
        });
        add(_clock_plot_tb);
        _clock_plot_tb.setVisible(false);
    }

    /** Reseed the Time | Div toggle from the current tree and show/hide the whole row (so it collapses) depending on
     *  whether the tree can be laid out both ways. The divergence button's TOOLTIP is rebuilt per tree: a value
     *  derived from a clock rate is an inference from the model that produced the tree, not something the file
     *  recorded, and a reader should be able to find that out before quoting it. */
    void populateBranchLengthsControl() {
        if (_branch_lengths_panel == null) {
            return;
        }
        final TreePanel tp = getMainPanel().getCurrentTreePanel();
        final boolean applicable = (tp != null) && (tp.getPhylogeny() != null)
                && tp.isBranchLengthToggleApplicable();
        if (applicable) {
            final BranchLengthLayout.DIVERGENCE_SOURCE source = BranchLengthLayout
                    .divergenceSource(tp.getPhylogeny());
            describe(_branch_length_time_tb, BRANCH_LENGTH_TIME_TIP);
            describe(_branch_length_div_tb,
                     (source == BranchLengthLayout.DIVERGENCE_SOURCE.CLOCK_RATE) ? BRANCH_LENGTH_DIV_DERIVED_TIP
                             : BRANCH_LENGTH_DIV_STORED_TIP);
        }
        if (tp != null) {
            // reseed WITHOUT firing: setSelected on a grouped toggle does not fire an ActionEvent, so no guard needed.
            // Also when the row is about to be hidden: a switch the tree REFUSED (a rate taken away since the row
            // was shown) must not leave Div pressed on a tree that is showing time.
            if (tp.getBranchLengthMode() == BranchLengthLayout.MODE.DIVERGENCE) {
                _branch_length_div_tb.setSelected(true);
            }
            else {
                _branch_length_time_tb.setSelected(true);
            }
        }
        // ...and the row stays while DIVERGENCE is on screen, whatever the tree has lost since: it is the way back
        final boolean shown = applicable
                || ((tp != null) && (tp.getBranchLengthMode() == BranchLengthLayout.MODE.DIVERGENCE));
        boolean changed = _branch_lengths_panel.isVisible() != shown;
        _branch_lengths_panel.setVisible(shown);
        if (_clock_plot_tb != null) {
            final boolean clock = (tp != null) && tp.isClockPlotOffered();
            changed |= _clock_plot_tb.isVisible() != clock;
            _clock_plot_tb.setVisible(clock);
            _clock_plot_tb.setSelected((getMainPanel().getMainFrame() != null)
                    && (getMainPanel().getMainFrame().clockPlotWindow() != null));
        }
        if (changed) {
            revalidate();
            repaint();
        }
    }

    /** Reseed the "Branch lengths" dropdown to the Time default WITHOUT firing the listener (for Reset to Defaults; the
     *  per-tab TreePanel model is reset separately via {@code resetBranchLengthModeToDefault}). */
    void setBranchLengthsSelectionToTime() {
        if (_branch_length_time_tb != null) {
            _branch_length_time_tb.setSelected(true);
        }
    }

    /** Test hook: the Time button's tooltip, which says where the lengths in time come from. */
    String branchLengthTimeTooltipForTest() {
        return (_branch_length_time_tb == null) ? null : _branch_length_time_tb.getToolTipText();
    }

    /** Test hook: the Div button's tooltip, which says whether the divergence is recorded or derived. */
    String branchLengthDivTooltipForTest() {
        return (_branch_length_div_tb == null) ? null : _branch_length_div_tb.getToolTipText();
    }

    /** Test hook: the Clock plot button. */
    JToggleButton clockPlotButtonForTest() {
        return _clock_plot_tb;
    }

    /** Test hook: whether the Time | Div control is currently visible. */
    boolean isBranchLengthsControlVisible() {
        return (_branch_lengths_panel != null) && _branch_lengths_panel.isVisible();
    }

    /** Test hook: the "Branch lengths" dropdown's selected item as a string. */
    String getBranchLengthsSelection() {
        // the canonical mode label, not the button's shortened text, so a test stays about the MODE
        return ((_branch_length_div_tb != null) && _branch_length_div_tb.isSelected())
                ? BranchLengthLayout.MODE.DIVERGENCE.label()
                : BranchLengthLayout.MODE.TIME.label();
    }

    /** Test hook: select a "Branch lengths" mode the way a user would (fires the real actionPerformed dispatch). */
    void userSelectBranchLengthsForTest(final BranchLengthLayout.MODE mode) {
        // drive the REAL listener, the way a user click does (setSelected alone fires nothing on a grouped toggle)
        final JToggleButton b = (mode == BranchLengthLayout.MODE.DIVERGENCE) ? _branch_length_div_tb
                : _branch_length_time_tb;
        if (b != null) {
            b.doClick();
        }
    }

    /** Repopulate the "Color by:" dropdown from the currently displayed tree's properties. */
    /** Test hook: the "Color by" dropdown (its items are the raw refs; a renderer prettifies the display). */
    JComboBox<String> colorByPropertyBoxForTest() {
        return _color_by_property_cb;
    }

    void populateColorByPropertyBox() {
        if (_color_by_property_cb == null) {
            return;
        }
        final TreePanel tp = getMainPanel().getCurrentTreePanel();
        _color_by_property_cb.removeActionListener(this);
        _color_by_property_cb.removeAllItems();
        _color_by_property_cb.addItem(COLOR_BY_PROPERTY_NONE);
        if ((tp != null) && (tp.getPhylogeny() != null)) {
            // the TREE's candidates (kept fields included), never the displayed subtree's: a view does not change
            // what is offered
            for (final PropertyColorScheme.VisCandidate c : tp.getVisualizationCandidates()) {
                _color_by_property_cb.addItem(c._ref);
            }
            // reflect the tree panel's current state
            _color_by_property_cb.setSelectedItem(
                    (tp.getPropertyColorScheme() != null) ? tp.getPropertyColorScheme().getRef()
                            : COLOR_BY_PROPERTY_NONE);
        }
        _color_by_property_cb.addActionListener(this);
        // "Color Branches" is offered where there is a field to color by
        final JPanel branches = _checkbox_panels.get(DisplayOption.COLOR_BRANCHES);
        final boolean offered = _color_by_property_cb.getItemCount() > 1;
        if ((branches != null) && (branches.isVisible() != offered)) {
            branches.setVisible(offered);
            revalidate();
            repaint();
        }
    }

    /** Demo gallery: colour the current tree by a property, reflected in the "Color by" dropdown. Populates the box,
     *  selects the ref in it, and drives the render. For a demo tree the ref is always a colourable option (so the
     *  dropdown reflects it); the explicit setter is a fallback ensuring the render even if the combo did not fire. */
    void demoSelectColorByProperty(final String ref) {
        populateColorByPropertyBox();
        if (_color_by_property_cb != null) {
            _color_by_property_cb.setSelectedItem(ref);
        }
        final TreePanel tp = getMainPanel().getCurrentTreePanel();
        if (tp != null) {
            tp.setColorByPropertyRef(ref); // ensure the render even if the combo selection did not change/fire
            tp.repaint();
        }
    }

    /** Demo gallery: turn on ancestral-state pies for a discrete trait, reflected in the "Ancestral pie" dropdown. */
    void demoSelectAncestralPie(final String trait) {
        populateAncestralPieBox();
        if (_ancestral_pie_property_cb != null) {
            _ancestral_pie_property_cb.setSelectedItem(trait);
        }
        final TreePanel tp = getMainPanel().getCurrentTreePanel();
        if (tp != null) {
            tp.setAncestralPieTrait(trait);
            tp.repaint();
        }
    }

    void setupControls() {
        setupTopRow();
        nextRowGap(SECTION_GAP); // more space between the top row and the layout row
        setupLayoutButtons();
        nextRowGap(TIGHT_GAP); // layout and P/A/C are both "how the tree is drawn" -- keep them as one block
        setupTreeDisplayTypeOptions();
        nextRowGap(TIGHT_GAP); // Time|Div answers the same question as P/A/C -- keep it in that block
        setupBranchLengthsControl();
        nextRowGap(SECTION_GAP); // more space between the layout block and "Color by"
        setupColorByProperty();
        setupSizeByProperty();
        setupAncestralPieProperty();
        setupDisplayCheckboxes();
        // Zoom and quick edit buttons
        nextRowGap(SECTION_GAP);
        addButtons();
        nextRowGap(SECTION_GAP);
        setupSearchOptions();
        setupSearchTools0();
        nextRowGap(TIGHT_GAP); // less space between Search (A) and Search (B)
        setupSearchTools1();
        nextRowGap(TIGHT_GAP);
        setupSearchCombine(); // adaptive "Combine A & B" control (hidden until both boxes have a query)
        setupDateFilter(); // the From / To date sliders (hidden unless the tree has a numeric date field)
        setupSearchNavigation();
        addControlPanelGlue();
    }

    // ---- Search options ---------------------------------------------------------------------
    // The redesigned search tool: each search box (A/B) has its own FIELD selector (what to look at) and
    // MODE selector (how to compare) -- see setupSearchTools0/1. Only two modifiers stay as checkboxes here,
    // because they apply to BOTH boxes and are orthogonal to any field/mode: "Match Case" and "Inverse".
    // (The old "Words"/"Regex" folded into the mode selector; "Properties" into per-property field entries;
    // "Visible" was retired.) The two checkboxes drive the Options state that the searches read.
    private JCheckBox _search_case_sensitive_cb;
    private JCheckBox _search_inverse_cb;
    private JCheckBox _search_only_matches_cb;
    private JComboBox<SearchField> _search_field_0;
    private JComboBox<SearchField> _search_field_1;
    private JComboBox<SearchMode> _search_mode_0;
    private JComboBox<SearchMode> _search_mode_1;
    private JTextField _search_range_tf_0;    // the RANGE upper bound; shown only in range mode
    private JTextField _search_range_tf_1;
    private JPanel _search_range_panel_0;     // wraps the range field so it collapses to no space when hidden
    private JPanel _search_range_panel_1;
    // value-autocomplete popups: offer the selected field's existing values as you type in the value box
    private SearchValueAutocomplete _search_autocomplete_0;
    private SearchValueAutocomplete _search_autocomplete_1;
    // "Combine A & B" control: 0 = independent (dual-highlight, default) / 1 = AND (A ∩ B) / 2 = OR (A ∪ B). Adaptive:
    // the panel is shown only when BOTH boxes have a query, so it costs no panel space for the common single search.
    private JComboBox<String> _search_combine_combo;
    private JPanel            _search_combine_panel;
    private boolean           _search_was_combined; // the last search produced a combined (not dual) result
    private Phylogeny _search_fields_tree;    // identity guard: the tree the field lists were last built for
    private List<String> _search_fields_sig;  // last-built field signatures (label + numeric-ness), to skip a no-op
    // set while re-seeding the search combos programmatically (e.g. Reset to Defaults / per-tree rebuild), so
    // their listeners don't fire a spurious search mid-adjust.
    private boolean _search_controls_adjusting;
    // remember-last (in-session): each box keeps its chosen field + its last string / numeric mode, so switching
    // field KIND (which repopulates the mode combo) or navigating to another tree doesn't reset the user's choice.
    private String _last_field_label_0;
    private String _last_field_label_1;
    private SearchMode _last_string_mode_0 = SearchMode.CONTAINS;
    private SearchMode _last_string_mode_1 = SearchMode.CONTAINS;
    private SearchMode _last_numeric_mode_0 = SearchMode.EQ;
    private SearchMode _last_numeric_mode_1 = SearchMode.EQ;

    void setupSearchOptions() {
        final JLabel header = new JLabel("Search Options:");
        bold(header);
        add(header);
        _search_case_sensitive_cb = new JCheckBox(MainFrame.SEARCH_CASE_SENSITIVE_LABEL);
        _search_inverse_cb = new JCheckBox(MainFrame.INVERSE_SEARCH_RESULT_LABEL);
        _search_case_sensitive_cb.setToolTipText("Search is case sensitive");
        _search_inverse_cb.setToolTipText("Select the nodes that do NOT match");
        final Options o = getOptions();
        if (o != null) {
            _search_case_sensitive_cb.setSelected(o.isSearchCaseSensitive());
            _search_inverse_cb.setSelected(o.isInverseSearchResult());
        }
        final ActionListener l = new ActionListener() {
            @Override
            public void actionPerformed(final ActionEvent e) {
                searchOptionChanged();
            }
        };
        _search_only_matches_cb = new JCheckBox(MainFrame.SHOW_ONLY_MATCHES_LABEL);
        _search_only_matches_cb.setToolTipText(MainFrame.SHOW_ONLY_MATCHES_LABEL
                + ": take every tip the search does not speak for out of the picture and lay the tree out on the rest."
                + " A tip speaks for itself; a found clade (by name, taxonomy, branch event or a number of its own) is"
                + " shown whole; a value found on an ancestor in another field shows only the tips below that state"
                + " none. The tree is not changed: files, edits and re-rooting use every tip");
        if (o != null) {
            _search_only_matches_cb.setSelected(o.isShowOnlyMatches());
        }
        for (final JCheckBox cb : new JCheckBox[] { _search_case_sensitive_cb, _search_inverse_cb,
                _search_only_matches_cb }) {
            cb.setFocusPainted(false);
            cb.setMargin(new Insets(0, 0, 0, 0)); // trim vertical padding so the checkboxes pack tightly
            cb.addActionListener(l);
        }
        nextRowGap(CHECKBOX_GAP);
        add(searchOptionsRow(_search_case_sensitive_cb, _search_inverse_cb));
        nextRowGap(CHECKBOX_GAP);
        add(_search_only_matches_cb);
        _tips_shown_tree_button = new JButton(TIPS_SHOWN_TREE_LABEL);
        _tips_shown_tree_button.setFocusPainted(false);
        // (never the widest thing in the panel: the panel's width is the search boxes')
        _tips_shown_tree_button.setPreferredSize(new Dimension(10, _tips_shown_tree_button.getPreferredSize().height));
        _tips_shown_tree_button.setMargin(new Insets(2, 2, 2, 2));
        _tips_shown_tree_button.addActionListener(e -> {
            if (getMainFrame() instanceof MainFrameApplication) {
                ((MainFrameApplication) getMainFrame()).createTreeFromTipsShown();
            }
        });
        nextRowGap(CHECKBOX_GAP);
        add(_tips_shown_tree_button);
        syncTipsShownTreeButton();
    }

    static final String TIPS_SHOWN_TREE_LABEL = "Tree from Tips Shown";
    static final String TIPS_SHOWN_TREE_TIP = TIPS_SHOWN_TREE_LABEL
            + ": cut the tips shown out into a new tree, opened in a new tab (this tree is left as it is)";
    static final String TIPS_SHOWN_TREE_IN_VIEW = TIPS_SHOWN_TREE_LABEL
            + ": return to the whole tree first (not in a subtree view)";
    static final String TIPS_SHOWN_TREE_NO_FILTER = TIPS_SHOWN_TREE_LABEL
            + ": cut the tips shown out into a new tree. Tick Show Only Matches first, so that a search is holding"
            + " tips back";
    private JButton _tips_shown_tree_button;

    /** Why "Tree from Tips Shown" does not apply to the tab in front, as the button's tooltip; null where
     *  it does. */
    String tipsShownTreeRefusal() {
        final TreePanel tp = getCurrentTreePanel();
        if ((tp == null) || !tp.isTipFilterOn()) {
            return TIPS_SHOWN_TREE_NO_FILTER;
        }
        return tp.isCurrentTreeIsSubtree() ? TIPS_SHOWN_TREE_IN_VIEW : null;
    }

    /** Greys the button, with the reason as its tooltip, wherever no search holds tips back or a subtree is shown. */
    void syncTipsShownTreeButton() {
        if (_tips_shown_tree_button != null) {
            final String why = tipsShownTreeRefusal();
            _tips_shown_tree_button.setEnabled(why == null);
            _tips_shown_tree_button.setToolTipText((why == null) ? TIPS_SHOWN_TREE_TIP : why);
        }
    }

    JButton tipsShownTreeButtonForTest() {
        return _tips_shown_tree_button;
    }

    /** A field selector (what a query is matched against) for one search box. Seeded with the static text fields;
     *  {@link #rebuildSearchFields(boolean)} then tailors it to the loaded tree (only present fields + one entry per
     *  custom property + numeric built-ins). "Any text field" (index 0) is the default = search-everything. */
    private JComboBox<SearchField> makeSearchFieldCombo(final boolean box_a) {
        final JComboBox<SearchField> combo = new JComboBox<>(SearchField.stringMenuFields());
        combo.setSelectedIndex(0); // "Any text field"
        combo.setToolTipText("Which node data to search");
        styleSearchCombo(combo);
        combo.addActionListener(e -> {
            if (!_search_controls_adjusting) {
                onSearchFieldChanged(box_a);
            }
        });
        return combo;
    }

    /** A match-mode selector (how a query is compared) for one search box. Holds the string modes or the numeric
     *  operators depending on the selected field's type (see {@link #reconcileModeCombo(boolean)}); the default is
     *  the first entry ("contains" for text, "=" for numbers). */
    private JComboBox<SearchMode> makeSearchModeCombo(final boolean box_a) {
        final JComboBox<SearchMode> combo = new JComboBox<>(SearchMode.stringModes());
        combo.setSelectedIndex(0); // "contains"
        combo.setToolTipText("How to match");
        styleSearchCombo(combo);
        combo.addActionListener(e -> {
            if (!_search_controls_adjusting) {
                onSearchModeChanged(box_a);
            }
        });
        return combo;
    }

    /** Reacts to a field-selector change: switch the mode set to match the field's type, show/hide the range
     *  field, then re-run that box's search. */
    private void onSearchFieldChanged(final boolean box_a) {
        dismissAutocomplete(box_a); // the value set / eligibility changed with the field; recompute on next open
        final SearchField f = (SearchField) (box_a ? _search_field_0 : _search_field_1).getSelectedItem();
        if (f != null) { // remember this box's field so a later per-tree rebuild re-selects it when available
            if (box_a) {
                _last_field_label_0 = f.label();
            }
            else {
                _last_field_label_1 = f.label();
            }
        }
        reconcileModeCombo(box_a);
        updateRangeFieldVisibility(box_a);
        if (box_a) {
            search0();
        }
        else {
            search1();
        }
    }

    /** Reacts to a mode-selector change: remember it (per box, per kind), show/hide the range field, re-run. */
    private void onSearchModeChanged(final boolean box_a) {
        dismissAutocomplete(box_a); // regex mode suppresses the popup; other modes keep it -- recompute on next open
        final SearchField f = (SearchField) (box_a ? _search_field_0 : _search_field_1).getSelectedItem();
        final SearchMode m = (SearchMode) (box_a ? _search_mode_0 : _search_mode_1).getSelectedItem();
        if ((f != null) && (m != null)) {
            rememberMode(box_a, f.isNumeric(), m);
        }
        updateRangeFieldVisibility(box_a);
        if (box_a) {
            search0();
        }
        else {
            search1();
        }
    }

    private SearchMode rememberedMode(final boolean box_a, final boolean numeric) {
        if (box_a) {
            return numeric ? _last_numeric_mode_0 : _last_string_mode_0;
        }
        return numeric ? _last_numeric_mode_1 : _last_string_mode_1;
    }

    private void rememberMode(final boolean box_a, final boolean numeric, final SearchMode m) {
        if (box_a) {
            if (numeric) {
                _last_numeric_mode_0 = m;
            }
            else {
                _last_string_mode_0 = m;
            }
        }
        else if (numeric) {
            _last_numeric_mode_1 = m;
        }
        else {
            _last_string_mode_1 = m;
        }
    }

    /** Makes the box's mode combo hold the numeric operators when its field is numeric, else the string modes --
     *  repopulating (and resetting to the first mode) only when the kind actually flips. Runs under the adjusting
     *  guard so it fires no search. */
    private void reconcileModeCombo(final boolean box_a) {
        final JComboBox<SearchField> fc = box_a ? _search_field_0 : _search_field_1;
        final JComboBox<SearchMode> mc = box_a ? _search_mode_0 : _search_mode_1;
        if ((fc == null) || (mc == null)) {
            return;
        }
        final SearchField f = (SearchField) fc.getSelectedItem();
        if (f == null) {
            return;
        }
        final SearchMode current = (SearchMode) mc.getSelectedItem();
        final boolean is_numeric_now = (current != null) && current.isNumeric();
        if ((mc.getItemCount() > 0) && (f.isNumeric() == is_numeric_now)) {
            return; // already the right set
        }
        final boolean was_adjusting = _search_controls_adjusting;
        _search_controls_adjusting = true;
        try {
            mc.removeAllItems();
            for (final SearchMode m : (f.isNumeric() ? SearchMode.numericModes() : SearchMode.stringModes())) {
                mc.addItem(m);
            }
            // restore this box's last-used mode of the new kind (remember-last), not always the first entry
            mc.setSelectedItem(rememberedMode(box_a, f.isNumeric()));
        }
        finally {
            _search_controls_adjusting = was_adjusting;
        }
    }

    /** Shows the box's range upper-bound field only when its mode is {@link SearchMode#RANGE}. */
    private void updateRangeFieldVisibility(final boolean box_a) {
        final JComboBox<SearchMode> mc = box_a ? _search_mode_0 : _search_mode_1;
        final JPanel panel = box_a ? _search_range_panel_0 : _search_range_panel_1;
        if ((mc == null) || (panel == null)) {
            return;
        }
        final boolean show = (mc.getSelectedItem() == SearchMode.RANGE);
        if (panel.isVisible() != show) {
            panel.setVisible(show);
            revalidate();
            repaint();
        }
    }

    /**
     * Tailors the two field selectors to the currently displayed tree (see {@link SearchField#availableFields}).
     * Identity-guarded: a {@code false} force is a no-op when the tree hasn't changed (so it costs nothing on the
     * per-search repaint path); pass {@code true} after a data edit on the SAME tree (e.g. importing annotations).
     * Preserves the user's selection by label, and only repopulates the combos when the field list actually
     * differs -- runs under the adjusting guard so it launches no search.
     */
    void rebuildSearchFields(final boolean force) {
        if ((_search_field_0 == null) || (_search_field_1 == null) || (_mainpanel == null)) {
            return;
        }
        final Phylogeny phy = _mainpanel.getCurrentPhylogeny();
        final TreePanel tp = _mainpanel.getCurrentTreePanel();
        final boolean root_free = (tp != null) && tp.hidesRootDependentValues();
        if (!force && (phy == _search_fields_tree) && (root_free == _search_fields_root_free)) {
            return;
        }
        _search_fields_root_free = root_free;
        // (every tip, also those Show Only Matches holds back: a search looks at the whole tree)
        final List<SearchField> fields = (tp == null) ? SearchField.availableFields(phy, root_free)
                : tp.readWholeTree(() -> SearchField.availableFields(phy, root_free));
        // the signature includes each field's KIND (numeric vs string), not just its label, so a custom property
        // that flips numeric<->string (e.g. re-import changes its values) repopulates rather than keeping a stale
        // field of the wrong kind.
        final List<String> sig = new ArrayList<String>();
        for (final SearchField f : fields) {
            sig.add(f.label() + "\t" + f.isNumeric());
        }
        refreshDateFilter(phy, tp, fields); // (the tree, or its data, changed: the dates' range with it)
        _search_fields_tree = phy;
        if (sig.equals(_search_fields_sig)) {
            return; // same fields (label AND kind) -> keep the current selection untouched
        }
        _search_fields_sig = sig;
        _search_controls_adjusting = true;
        try {
            repopulateFieldCombo(_search_field_0, fields, true);
            repopulateFieldCombo(_search_field_1, fields, false);
        }
        finally {
            _search_controls_adjusting = false;
        }
    }

    private void repopulateFieldCombo(final JComboBox<SearchField> combo, final List<SearchField> fields,
                                      final boolean box_a) {
        // prefer this box's remembered field (remember-last), falling back to the current selection; so switching
        // to a tree that lacks it and back restores it rather than sticking at "Any text".
        final SearchField prev = (SearchField) combo.getSelectedItem();
        String want_label = box_a ? _last_field_label_0 : _last_field_label_1;
        if ((want_label == null) && (prev != null)) {
            want_label = prev.label();
        }
        combo.removeAllItems();
        int select = 0;
        for (int i = 0; i < fields.size(); i++) {
            combo.addItem(fields.get(i));
            if (fields.get(i).label().equals(want_label)) {
                select = i;
            }
        }
        if (combo.getItemCount() > 0) {
            combo.setSelectedIndex(select);
        }
        reconcileModeCombo(box_a);          // the (re)selected field may be a different kind than before
        updateRangeFieldVisibility(box_a);
    }

    /** The range upper-bound text field for a box; typing in it re-runs that box's (numeric range) search. */
    private JTextField makeRangeField(final boolean box_a) {
        final JTextField tf = new JTextField(3);
        tf.setToolTipText("Range upper bound");
        installTextUndo(tf);
        tf.addKeyListener(new KeyAdapter() {

            @Override
            public void keyReleased(final KeyEvent e) {
                if (isNonEditingKey(e.getKeyCode())) {
                    return; // caret-navigation keys don't change the range bound -> don't re-run the search
                }
                if (box_a) {
                    search0();
                }
                else {
                    search1();
                }
            }
        });
        return tf;
    }

    /** Wraps a range field with a "to" label; the whole row is hidden (and takes no space) unless in range mode. */
    private JPanel makeRangePanel(final JTextField range_tf) {
        final JPanel p = new JPanel(new BorderLayout(2, 0));
        p.setBackground(getBackground());
        final JLabel to = new JLabel("to ");
        p.add(to, BorderLayout.WEST);
        p.add(range_tf, BorderLayout.CENTER);
        p.setVisible(false);
        return p;
    }

    /** Shared styling for the search field/mode combos: the small control-panel font, a label renderer (so the
     *  combo shows each field's/mode's friendly label), and a tiny preferred width so the full-width GridBag row
     *  stretches them without the widest item forcing the whole panel wider. */
    private void styleSearchCombo(final JComboBox<?> combo) {
        combo.setRenderer(SEARCH_LABEL_RENDERER);
        combo.setPreferredSize(new Dimension(10, combo.getPreferredSize().height));
    }

    /** Renders a {@link SearchField}/{@link SearchMode} combo entry by its friendly {@code label()}. */
    private static final DefaultListCellRenderer SEARCH_LABEL_RENDERER = new DefaultListCellRenderer() {

        @Override
        public Component getListCellRendererComponent(final JList<?> list, final Object value, final int index,
                                                      final boolean is_selected, final boolean has_focus) {
            final Object text = (value instanceof SearchField) ? ((SearchField) value).label()
                    : (value instanceof SearchMode) ? ((SearchMode) value).label() : value;
            return super.getListCellRendererComponent(list, text, index, is_selected, has_focus);
        }
    };

    // ---- test hooks for the search tool -------------------------------------------------------

    int searchModeCountForTest() {
        return ( _search_mode_0 != null ) ? _search_mode_0.getItemCount() : 0;
    }

    SearchField getSearchFieldForTest(final boolean box_a) {
        return (SearchField) ( box_a ? _search_field_0 : _search_field_1 ).getSelectedItem();
    }

    SearchMode getSearchModeForTest(final boolean box_a) {
        return (SearchMode) ( box_a ? _search_mode_0 : _search_mode_1 ).getSelectedItem();
    }

    void setSearchModeForTest(final boolean box_a, final SearchMode mode) {
        _search_controls_adjusting = true;
        try {
            ( box_a ? _search_mode_0 : _search_mode_1 ).setSelectedItem( mode );
            updateRangeFieldVisibility( box_a );
        }
        finally {
            _search_controls_adjusting = false;
        }
    }

    List<String> searchFieldLabelsForTest(final boolean box_a) {
        final JComboBox<SearchField> c = box_a ? _search_field_0 : _search_field_1;
        final List<String> out = new ArrayList<String>();
        for ( int i = 0; i < c.getItemCount(); i++ ) {
            out.add( c.getItemAt( i ).label() );
        }
        return out;
    }

    /** Selects a field by its label and reconciles the mode combo to its type (numeric vs string), without firing
     *  a search -- the test then sets the mode + value and calls search0()/search1() itself. */
    void setSearchFieldByLabelForTest(final boolean box_a, final String label) {
        final JComboBox<SearchField> c = box_a ? _search_field_0 : _search_field_1;
        _search_controls_adjusting = true;
        try {
            boolean found = false;
            for ( int i = 0; i < c.getItemCount(); i++ ) {
                if ( c.getItemAt( i ).label().equals( label ) ) {
                    c.setSelectedIndex( i );
                    found = true;
                    break;
                }
            }
            if ( !found ) {
                throw new IllegalArgumentException( "no such search field: " + label );
            }
            reconcileModeCombo( box_a );
            updateRangeFieldVisibility( box_a );
        }
        finally {
            _search_controls_adjusting = false;
        }
    }

    boolean rangeFieldVisibleForTest(final boolean box_a) {
        final JPanel p = box_a ? _search_range_panel_0 : _search_range_panel_1;
        return ( p != null ) && p.isVisible();
    }

    void setRangeHighForTest(final boolean box_a, final String text) {
        ( box_a ? _search_range_tf_0 : _search_range_tf_1 ).setText( text );
    }

    /** Simulates a USER field selection (fires the real listener, so remember-last records it), for tests. */
    void userSelectFieldForTest(final boolean box_a, final String label) {
        final JComboBox<SearchField> c = box_a ? _search_field_0 : _search_field_1;
        for ( int i = 0; i < c.getItemCount(); i++ ) {
            if ( c.getItemAt( i ).label().equals( label ) ) {
                c.setSelectedIndex( i );
                return;
            }
        }
        throw new IllegalArgumentException( "no such search field: " + label );
    }

    /** Simulates a USER mode selection (fires the real listener, so remember-last records it), for tests. */
    void userSelectModeForTest(final boolean box_a, final SearchMode m) {
        ( box_a ? _search_mode_0 : _search_mode_1 ).setSelectedItem( m );
    }

    void setSearchCaseSensitiveForTest(final boolean b) {
        _search_case_sensitive_cb.setSelected( b );
    }

    void setSearchInverseForTest(final boolean b) {
        _search_inverse_cb.setSelected( b );
    }

    /** A cheap repaint of just the tree canvas after a search: the found-set highlight is the only thing that
     *  changed, so a search must NOT run the full layout recalc of displayedPhylogenyMightHaveChanged(true) (which,
     *  per keystroke on a large tree, re-measures every label -- the dominant search-lag source). */
    private void repaintTreeAfterSearch() {
        if ((_mainpanel != null) && (_mainpanel.getCurrentTreePanel() != null)) {
            _mainpanel.getCurrentTreePanel().repaint();
        }
    }

    /** Draws a red "error" outline on a box's query field (and its range field) when the current query can never
     *  match: an uncompilable regular expression, or a non-numeric operand on a numeric field. Because the search
     *  runs on every keystroke (no Enter button), this passive cue -- not a dialog -- is the right signal for a
     *  query that is only transiently invalid while being typed. Uses FlatLaf's {@code JComponent.outline}. */
    private void updateSearchFieldValidity(final boolean box_a) {
        final JComboBox<SearchField> fc = box_a ? _search_field_0 : _search_field_1;
        final JComboBox<SearchMode> mc = box_a ? _search_mode_0 : _search_mode_1;
        if ((fc == null) || (mc == null)) {
            return;
        }
        final SearchField field = (SearchField) fc.getSelectedItem();
        final SearchMode mode = (SearchMode) mc.getSelectedItem();
        final JTextField value_tf = box_a ? _search_tf_0 : _search_tf_1;
        final JTextField range_tf = box_a ? _search_range_tf_0 : _search_range_tf_1;
        setOutlineError(value_tf, isSearchQueryInvalid(field, mode, (value_tf == null) ? null : value_tf.getText()));
        setOutlineError(range_tf, (mode == SearchMode.RANGE)
                && isSearchQueryInvalid(field, mode, (range_tf == null) ? null : range_tf.getText()));
    }

    /** Whether a NON-EMPTY query can never match: an invalid regex (REGEX mode), or a non-number on a numeric
     *  field. An empty query is not "invalid" -- it just clears the search. */
    private static boolean isSearchQueryInvalid(final SearchField field, final SearchMode mode, final String text) {
        if ((field == null) || (mode == null) || ForesterUtil.isEmpty(text) || ForesterUtil.isEmpty(text.trim())) {
            return false;
        }
        if (field.isNumeric()) {
            return SearchMatcher.parseFiniteDouble(text) == null;
        }
        return (mode == SearchMode.REGEX) && !SearchMatcher.isCompilableRegex(text);
    }

    private static void setOutlineError(final JTextField tf, final boolean error) {
        if (tf == null) {
            return;
        }
        final Object want = error ? "error" : null;
        if (!java.util.Objects.equals(tf.getClientProperty("JComponent.outline"), want)) {
            tf.putClientProperty("JComponent.outline", want);
            tf.repaint();
        }
    }

    private JPanel searchOptionsRow(final JCheckBox a, final JCheckBox b) {
        final JPanel p = new JPanel(new GridLayout(1, 2, 0, 0));
        p.add(a);
        p.add(b);
        return p;
    }

    /**
     * Pushes the two shared search modifiers (Match Case, Inverse) into {@link Options}, then re-runs BOTH
     * searches and repaints so the change is reflected immediately (the old menu got the repaint for free when
     * it closed). The field/mode selectors are per-box and re-run only their own box from their own listeners.
     */
    private void searchOptionChanged() {
        final Options o = getOptions();
        o.setSearchCaseSensitive(_search_case_sensitive_cb.isSelected());
        o.setInverseSearchResult(_search_inverse_cb.isSelected());
        o.setShowOnlyMatches(_search_only_matches_cb.isSelected());
        reRunSearches();
    }

    /**
     * The single sun/moon theme switch shown at the very top of the control panel, just above the P/A/C
     * display-type selector (it replaced the former pair of "Light"/"Dark" radio buttons -- one control, one
     * click, no reading required). The button always offers the theme it will switch TO: a crescent moon while
     * the light theme is active, a sun while the dark one is. It drives {@link MainFrame#setDarkMode(boolean)}
     * directly, and {@code setDarkMode} calls {@link #updateThemeToggle()} back, so the glyph stays correct no
     * matter who flipped the theme (this button, a restart, or Reset to Defaults). An embedded viewer has none:
     * the theme is its host's.
     */
    private void setupThemeToggle() {
        _theme_toggle_b = new JButton();
        _theme_toggle_b.setFocusPainted(false);
        // borderless, so a lone icon at the top of the panel reads as a switch rather than a stray button
        _theme_toggle_b.putClientProperty(FlatClientProperties.BUTTON_TYPE,
                FlatClientProperties.BUTTON_TYPE_TOOLBAR_BUTTON);
        _theme_toggle_b.setMargin(new Insets(3, 5, 3, 5));
        _theme_toggle_b.addActionListener(e -> getMainPanel().getMainFrame().setDarkMode(!isDarkTheme()));
        updateThemeToggle();
    }

    /**
     * The panel's first row: the arrow that hides the panel, at the left, where the arrow that brings it back will
     * stand (so a second click at the same place undoes the first), and the theme switch in the middle.
     */
    private void setupTopRow() {
        _hide_panel_b = panelArrow(ControlButtonIcon.Kind.HIDE_PANEL, HIDE_PANEL_TIP);
        _hide_panel_b.addActionListener(e -> getMainPanel().setControlPanelShown(false));
        final JPanel row = new JPanel(new BorderLayout());
        row.add(_hide_panel_b, BorderLayout.WEST);
        if (!getMainFrame()._embedded) {
            setupThemeToggle();
            final JPanel middle = new JPanel(new FlowLayout(FlowLayout.CENTER, 0, 0));
            middle.add(_theme_toggle_b);
            row.add(middle, BorderLayout.CENTER);
            row.add(Box.createHorizontalStrut(_hide_panel_b.getPreferredSize().width), BorderLayout.EAST);
        }
        add(row);
    }

    /** The button that hides the control panel, or the one that brings it back ({@link MainPanel}'s strip). */
    static JButton panelArrow(final ControlButtonIcon.Kind kind, final String tip) {
        final JButton b = new JButton(new ControlButtonIcon(kind, glyphIconSize()));
        b.setFocusPainted(false);
        b.putClientProperty(FlatClientProperties.BUTTON_TYPE, FlatClientProperties.BUTTON_TYPE_TOOLBAR_BUTTON);
        b.setMargin(new Insets(3, 3, 3, 3));
        describe(b, tip);
        return b;
    }

    /** How far below the panel's top edge the arrow that hides it stands. */
    int hidePanelButtonTop() {
        return getInsets().top + ROW_GAP + 2;
    }

    JButton hidePanelButtonForTest() {
        return _hide_panel_b;
    }

    /** True when the dark FlatLaf theme is the one currently installed. */
    private boolean isDarkTheme() {
        return getConfiguration().getUi() == Configuration.UI.FLAT_DARK;
    }

    /**
     * Re-seeds the theme toggle's glyph and tooltip from the LIVE theme. Called from {@link
     * MainFrame#setDarkMode(boolean)} (so every path that changes the theme updates the button) and from
     * {@link #resyncFromOptions()} (Reset to Defaults).
     */
    void updateThemeToggle() {
        if (_theme_toggle_b == null) {
            return;
        }
        final boolean dark = isDarkTheme();
        // the icon scales with the GUI font size, so it stays proportionate under a large-font / uiScale setup
        _theme_toggle_b.setIcon(new ThemeToggleIcon(dark, themeToggleIconSize())); // dark theme -> offer the sun (switch to light)
        final String what = dark ? "Switch to the light theme" : "Switch to the dark theme";
        _theme_toggle_b.setToolTipText(what);
        // the button carries no text, so spell the action out for assistive technology
        _theme_toggle_b.getAccessibleContext().setAccessibleName(what);
    }

    /** Test hook: true if the theme toggle is currently offering the DARK theme (i.e. it shows the moon). */
    boolean themeToggleOffersDark() {
        final Icon icon = (_theme_toggle_b == null) ? null : _theme_toggle_b.getIcon();
        return (icon instanceof ThemeToggleIcon) && ((ThemeToggleIcon) icon).isMoon();
    }

    /** Test hook: the theme toggle button itself (icon-only, so it cannot be found by button text). */
    JButton getThemeToggleButton() {
        return _theme_toggle_b;
    }

    /**
     * The phylogram/cladogram row -- the former "P" / "A" / "C" letter radios, now three mini-tree glyphs that
     * show what the setting does to the tips (ragged / dotted-out-to-a-column / flush). The letters were opaque
     * to anyone who had not read the manual; the tooltips carry the words.
     */
    void setupTreeDisplayTypeOptions() {
        final int size = displayTypeIconSize();
        _display_as_unaligned_phylogram_rb = new JToggleButton(
                new DisplayTypeIcon(DisplayTypeIcon.Kind.PHYLOGRAM, size));
        _display_as_aligned_phylogram_rb = new JToggleButton(
                new DisplayTypeIcon(DisplayTypeIcon.Kind.ALIGNED_PHYLOGRAM, size));
        _display_as_cladogram_rb = new JToggleButton(new DisplayTypeIcon(DisplayTypeIcon.Kind.CLADOGRAM, size));
        _display_as_buttongroup = new ButtonGroup();
        _display_as_buttongroup.add(_display_as_unaligned_phylogram_rb);
        _display_as_buttongroup.add(_display_as_aligned_phylogram_rb);
        _display_as_buttongroup.add(_display_as_cladogram_rb);
        describe(getDisplayAsUnalignedPhylogramRb(), PHYLOGRAM_TIP);
        describe(getDisplayAsAlignedPhylogramRb(), ALIGNED_PHYLOGRAM_TIP);
        describe(getDisplayAsCladogramRb(), CLADOGRAM_TIP);
        setupGlyphToggle(getDisplayAsUnalignedPhylogramRb());
        setupGlyphToggle(getDisplayAsAlignedPhylogramRb());
        setupGlyphToggle(getDisplayAsCladogramRb());
        getDisplayAsUnalignedPhylogramRb().addActionListener(this);
        getDisplayAsAlignedPhylogramRb().addActionListener(this);
        getDisplayAsCladogramRb().addActionListener(this);
        final JPanel p = new JPanel(new GridLayout(1, 3, 0, 0));
        p.add(_display_as_unaligned_phylogram_rb);
        p.add(_display_as_aligned_phylogram_rb);
        p.add(_display_as_cladogram_rb);
        add(p);
    }

    /**
     * The layout row: the FIVE primary display types as one exclusive group of tree glyphs -- rectangular with
     * the root at left / top / bottom, plus circular and unrooted. Layout family and orientation are the same
     * question ("how is this tree drawn?"), so they are one control rather than two: every layout is one click
     * away, and there is no hidden "which orientation do I come back to?" state.
     * <p>
     * The buttons do NOT re-implement the apply logic. A style change is routed through the (hidden) Type-menu
     * item, exactly as the Settings dialog does it, so {@link MainFrame#typeChanged(Object)} still runs the
     * whole established chain -- radial re-fit, the Triangular-to-Cladogram nudge, the zoom-cluster relabel,
     * radial-label auto-enable. An orientation-only change does the re-fit the style path would have done.
     */
    void setupLayoutButtons() {
        _layout_buttongroup = new ButtonGroup();
        final LayoutIcon.Kind[] kinds = LayoutIcon.Kind.values();
        final JPanel p = new JPanel(new GridLayout(1, kinds.length, 0, 0));
        final int size = glyphIconSize();
        for (final LayoutIcon.Kind kind : kinds) {
            final JToggleButton b = new JToggleButton(new LayoutIcon(kind, size));
            describe(b, layoutTooltip(kind));
            setupGlyphToggle(b);
            b.addActionListener(e -> applyLayoutChoice(kind));
            _layout_buttongroup.add(b);
            _layout_buttons.put(kind, b);
            p.add(b);
        }
        syncLayoutButtons();
        add(p);
    }

    /** Icon-only toggles in a narrow panel: no focus ring, and margins trimmed so five of them fit a row. */
    private void setupGlyphToggle(final JToggleButton b) {
        b.setFocusPainted(false);
        b.setMargin(new Insets(3, 1, 3, 1));
    }

    /** A control-panel action glyph, sized like the other icons on the panel. */
    private static Icon controlIcon(final ControlButtonIcon.Kind kind) {
        return new ControlButtonIcon(kind, glyphIconSize());
    }

    /** Shows EITHER a glyph or a text label on {@code b}, never both, clearing whichever is not in use. */
    private static void setIconOrText(final AbstractButton b, final Icon icon, final String text) {
        if (icon != null) {
            b.setText(null);
            b.setIcon(icon);
        }
        else {
            b.setIcon(null);
            b.setText(text);
        }
    }

    /** Tooltip + accessible name: these buttons carry no text, so the words have to live somewhere. */
    private static void describe(final AbstractButton b, final String text) {
        b.setToolTipText(text);
        b.getAccessibleContext().setAccessibleName(text);
    }

    /** The theme toggle's glyph size: scales with the GUI font (19 px at 12). Package-visible for its test. */
    static int themeToggleIconSize() {
        return Math.max(14, Math.round(Configuration.getGuiFontSize() * 1.6f));
    }

    /** Glyph size for the layout row: scales with the GUI font so it holds up at a large font size.
     *  Package-visible so ControlButtonIconTest can exercise the glyphs at the size that actually ships. */
    static int glyphIconSize() {
        return Math.max(13, Math.round(Configuration.getGuiFontSize() * 1.5f));
    }

    /**
     * Glyph HEIGHT for the P/A/C row (the icon derives its width from it). Bigger than the layout row's, because
     * those glyphs carry more -- a tree AND its tip labels -- and there are only three of them across the panel
     * instead of five, so the buttons are wide enough to show it.
     */
    static int displayTypeIconSize() {
        return Math.max(16, Math.round(Configuration.getGuiFontSize() * 1.85f));
    }

    private static String layoutTooltip(final LayoutIcon.Kind kind) {
        switch (kind) {
            case ROOT_LEFT:
                return "Rectangular, root at left";
            case ROOT_TOP:
                return "Rectangular, root at top";
            case ROOT_BOTTOM:
                return "Rectangular, root at bottom";
            case CIRCULAR:
                return "Circular";
            default:
                return "Unrooted";
        }
    }

    /** The tree orientation a layout button stands for, or null for the two radial layouts (where it is a no-op). */
    private static Options.TREE_ORIENTATION orientationFor(final LayoutIcon.Kind kind) {
        switch (kind) {
            case ROOT_LEFT:
                return Options.TREE_ORIENTATION.ROOT_LEFT;
            case ROOT_TOP:
                return Options.TREE_ORIENTATION.ROOT_TOP;
            case ROOT_BOTTOM:
                return Options.TREE_ORIENTATION.ROOT_BOTTOM;
            default:
                return null;
        }
    }

    /** True for the four styles that are drawn rectangularly (they differ only in how a branch joint is drawn). */
    static boolean isRectangularFamily(final Options.PHYLOGENY_GRAPHICS_TYPE t) {
        return (t != Options.PHYLOGENY_GRAPHICS_TYPE.CIRCULAR) && (t != Options.PHYLOGENY_GRAPHICS_TYPE.UNROOTED);
    }

    /** Which of the five layout buttons a (style, orientation) pair corresponds to. */
    static LayoutIcon.Kind layoutKindFor(final Options.PHYLOGENY_GRAPHICS_TYPE type,
                                         final Options.TREE_ORIENTATION orientation) {
        if (type == Options.PHYLOGENY_GRAPHICS_TYPE.CIRCULAR) {
            return LayoutIcon.Kind.CIRCULAR;
        }
        if (type == Options.PHYLOGENY_GRAPHICS_TYPE.UNROOTED) {
            return LayoutIcon.Kind.UNROOTED;
        }
        if (orientation == Options.TREE_ORIENTATION.ROOT_TOP) {
            return LayoutIcon.Kind.ROOT_TOP;
        }
        if (orientation == Options.TREE_ORIENTATION.ROOT_BOTTOM) {
            return LayoutIcon.Kind.ROOT_BOTTOM;
        }
        return LayoutIcon.Kind.ROOT_LEFT;
    }

    private void applyLayoutChoice(final LayoutIcon.Kind kind) {
        final MainFrame mf = (getMainPanel() == null) ? null : getMainPanel().getMainFrame();
        if (mf == null) {
            return;
        }
        final Options o = getOptions();
        final TreePanel tp = getMainPanel().getCurrentTreePanel();
        final Options.TREE_ORIENTATION orientation = orientationFor(kind);
        final boolean orientation_changed = (orientation != null) && (tp != null)
                && (tp.getTreeOrientation() != orientation);
        if (orientation != null) {
            // this TAB's orientation ...
            if (tp != null) {
                // set BEFORE the style change, so the re-fit that typeChanged does lands on the FINAL orientation
                tp.setTreeOrientation(orientation);
            }
            // ... and, because this is a deliberate user click, the default a NEW tab will be opened with (which
            // is also what persists across restarts) -- the same bargain the P/A/C buttons and the tree style make
            if (o != null) {
                o.setTreeOrientation(orientation);
            }
        }
        final JCheckBoxMenuItem target = typeMenuItemFor(kind, mf);
        if ((target != null) && (!target.isSelected() || !drawsStyle(tp, styleFor(kind)))) {
            target.doClick(); // MainFrame.typeChanged runs the whole established apply chain
        }
        else if (orientation_changed) {
            // same style, only the orientation moved: do the re-fit the style path would have done (orientation
            // swaps the layout's width and height, so a plain repaint would leave the old scroll extent)
            updateZoomButtonsForLayout();
            showWhole();
            getMainPanel().getCurrentTreePanel().repaint();
        }
        syncLayoutButtons();
        if (getMainPanel().getCurrentTreePanel() == null) {
            // no tree open: MainFrame.typeChanged guards its whole apply chain -- including the zoom-row
            // relabel -- behind a current-tree check, so do the relabel here or the buttons visibly do not
            // switch when a layout is chosen in an empty window
            updateZoomButtonsForLayout();
        }
        mf.refreshOpenSettingsDialog(); // the Rectangular-style dropdown greys out for the radial layouts
    }

    /** Whether {@code tp} is drawn in {@code style} (true with no tree). The Type menu cannot answer for a tree opened
     *  with a saved figure: it holds the style a NEW tree opens in, kept between sessions, and a figure's layout is its
     *  own tab's only ({@link MainPanel#addPhylogenyInNewTab}). */
    private static boolean drawsStyle(final TreePanel tp, final Options.PHYLOGENY_GRAPHICS_TYPE style) {
        return (tp == null) || (tp.getPhylogenyGraphicsType() == style);
    }

    /** The style a layout button draws in; a rectangular button returns to the remembered sub-style. */
    private Options.PHYLOGENY_GRAPHICS_TYPE styleFor(final LayoutIcon.Kind kind) {
        switch (kind) {
            case CIRCULAR:
                return Options.PHYLOGENY_GRAPHICS_TYPE.CIRCULAR;
            case UNROOTED:
                return Options.PHYLOGENY_GRAPHICS_TYPE.UNROOTED;
            default:
                return _last_rectangular_style;
        }
    }

    /** The hidden Type-menu item a layout button drives; a rectangular button returns to the remembered sub-style. */
    private JCheckBoxMenuItem typeMenuItemFor(final LayoutIcon.Kind kind, final MainFrame mf) {
        switch (kind) {
            case CIRCULAR:
                return mf._circular_type_cbmi;
            case UNROOTED:
                return mf._unrooted_type_cbmi;
            default:
                return rectangularMenuItem(_last_rectangular_style, mf);
        }
    }

    /** The hidden Type-menu item for one of the four rectangular sub-styles. */
    private static JCheckBoxMenuItem rectangularMenuItem(final Options.PHYLOGENY_GRAPHICS_TYPE style,
                                                         final MainFrame mf) {
        switch (style) {
            case EURO_STYLE:
                return mf._euro_type_cbmi;
            case ROUNDED:
                return mf._rounded_type_cbmi;
            case TRIANGULAR:
                return mf._triangular_type_cbmi;
            default:
                return mf._rectangular_type_cbmi;
        }
    }

    /** The rectangular sub-style in force -- the live one in a rectangular layout, the pending one in a radial. */
    Options.PHYLOGENY_GRAPHICS_TYPE getRectangularStyle() {
        return _last_rectangular_style;
    }

    /**
     * Sets the rectangular sub-style (what the Settings "Rectangular style" dropdown drives). In a rectangular
     * layout it applies immediately, through the hidden Type-menu item, so the established apply path runs.
     * <p>
     * In circular or unrooted it is REMEMBERED instead, and takes effect the moment a rectangular layout is
     * picked. Changing how a branch JOINT is drawn must never yank the user out of the radial layout they are
     * looking at -- but neither should the setting be unreachable there, since choosing it ahead of time is a
     * perfectly reasonable thing to do.
     */
    void setRectangularStyle(final Options.PHYLOGENY_GRAPHICS_TYPE style) {
        if ((style == null) || !isRectangularFamily(style)) {
            return;
        }
        _last_rectangular_style = style;
        final MainFrame mf = (getMainPanel() == null) ? null : getMainPanel().getMainFrame();
        if (mf == null) {
            return;
        }
        final TreePanel tp = getMainPanel().getCurrentTreePanel();
        if ((tp != null) && !isRectangularFamily(tp.getPhylogenyGraphicsType())) {
            return; // radial: remembered, applied on the way back to a rectangular layout
        }
        final JCheckBoxMenuItem item = rectangularMenuItem(style, mf);
        if ((item != null) && (!item.isSelected() || !drawsStyle(tp, style))) {
            item.doClick();
        }
    }

    /**
     * Re-seeds the layout row from the LIVE tree (style is per-tab) and the live orientation (global), and
     * remembers the current rectangular sub-style for the trip back from a radial layout. Called from {@link
     * MainFrame#typeChanged(Object)} (so a Settings-dialog style change updates the row too), {@link
     * #tabChanged()} and {@link #resyncFromOptions()} (Reset to Defaults). {@code setSelected} fires no
     * ActionListener, so this cannot loop back into {@link #applyLayoutChoice}.
     */
    void syncLayoutButtons() {
        if (_layout_buttons.isEmpty()) {
            return;
        }
        final Options o = safeOptions();
        final TreePanel tp = (getMainPanel() == null) ? null : getMainPanel().getCurrentTreePanel();
        Options.PHYLOGENY_GRAPHICS_TYPE type = (tp != null) ? tp.getPhylogenyGraphicsType()
                : ((o != null) ? o.getPhylogenyGraphicsType() : Options.PHYLOGENY_GRAPHICS_TYPE.RECTANGULAR);
        if (type == null) {
            type = Options.PHYLOGENY_GRAPHICS_TYPE.RECTANGULAR;
        }
        if (isRectangularFamily(type)) {
            _last_rectangular_style = type;
        }
        // the tab's own orientation, falling back to the shared default before any tab exists
        final Options.TREE_ORIENTATION orientation = (tp != null) ? tp.getTreeOrientation()
                : ((o != null) ? o.getTreeOrientation() : Options.TREE_ORIENTATION.ROOT_LEFT);
        final JToggleButton b = _layout_buttons.get(layoutKindFor(type, orientation));
        if (b != null) {
            b.setSelected(true);
        }
    }

    /** {@link #getOptions()} without the NPE while the panel is still being built into a half-wired MainPanel. */
    private Options safeOptions() {
        try {
            return getOptions();
        }
        catch ( final NullPointerException e ) {
            return null;
        }
    }

    /** Test hook: the layout button for a display type, so a test can click the real control. */
    JToggleButton getLayoutButton(final LayoutIcon.Kind kind) {
        return _layout_buttons.get(kind);
    }

    /** Test hook: which of the five layout buttons is currently lit. */
    LayoutIcon.Kind selectedLayoutKind() {
        for (final java.util.Map.Entry<LayoutIcon.Kind, JToggleButton> e : _layout_buttons.entrySet()) {
            if (e.getValue().isSelected()) {
                return e.getKey();
            }
        }
        return null;
    }

    void setUpControlsForDomainStrucures() {
        _domain_display_label = new JLabel("Domain Architectures:");
        bold(_domain_display_label);
        add(_domain_display_label);
        add(_domain_display_label);
        // drawn glyphs, not "d+" / "d-": a protein with its domains, stretched or squeezed (ControlButtonIcon)
        _zoom_in_domain_structure = new TypomaticJButton();
        _zoom_out_domain_structure = new TypomaticJButton();
        _zoom_in_domain_structure.setIcon(controlIcon(ControlButtonIcon.Kind.DOMAINS_WIDER));
        _zoom_out_domain_structure.setIcon(controlIcon(ControlButtonIcon.Kind.DOMAINS_NARROWER));
        _decr_domain_structure_evalue_thr = new JButton("-");
        _incr_domain_structure_evalue_thr = new JButton("+");
        // as tall as the zoom row's buttons: at the old 10 px a glyph was cut off top and bottom
        _zoom_in_domain_structure.setPreferredSize(new Dimension(10, ZOOM_BUTTON_HEIGHT));
        _zoom_out_domain_structure.setPreferredSize(new Dimension(10, ZOOM_BUTTON_HEIGHT));
        _decr_domain_structure_evalue_thr.setPreferredSize(new Dimension(10, 10));
        _incr_domain_structure_evalue_thr.setPreferredSize(new Dimension(10, 10));
        _incr_domain_structure_evalue_thr.setToolTipText("Increase the E-value threshold by a factor of 10");
        _decr_domain_structure_evalue_thr.setToolTipText("Decrease the E-value threshold by a factor of 10");
        describe(_zoom_in_domain_structure,
                "Widen the protein-domain track, so the architectures are drawn larger. The width comes out of the "
                + "same budget as everything else beside the tree, so widening it takes room from the alignment");
        describe(_zoom_out_domain_structure,
                "Narrow the protein-domain track, handing the width it gives up back to the alignment");
        _domain_structure_evalue_thr_tf = new JTextField(3);
        _domain_structure_evalue_thr_tf.setEditable(false);
        final JPanel d1_panel = new JPanel(new GridLayout(1, 2, 0, 0));
        final JPanel d2_panel = new JPanel(new GridLayout(1, 3, 0, 0));
        add(d1_panel);
        add(d2_panel);
        addJButton(_zoom_out_domain_structure, d1_panel);
        addJButton(_zoom_in_domain_structure, d1_panel);
        addJButton(_decr_domain_structure_evalue_thr, d2_panel);
        addJTextField(_domain_structure_evalue_thr_tf, d2_panel);
        addJButton(_incr_domain_structure_evalue_thr, d2_panel);
    }


    void setupSearchTools0() {
        final JLabel search_label = new JLabel("Search (A):");
        bold(search_label);
        add(search_label);
        search_label.setToolTipText(SEARCH_TIP_TEXT);
        _search_field_0 = makeSearchFieldCombo(true);
        _search_mode_0 = makeSearchModeCombo(true);
        add(_search_field_0);
        add(_search_mode_0);
        _search_found_label_0 = new JLabel();
        getSearchFoundCountsLabel0().setVisible(false);
        bold(_search_found_label_0);
        _search_tf_0 = new JTextField(3);
        _search_tf_0.setToolTipText(SEARCH_TIP_TEXT);
        installTextUndo(_search_tf_0);
        _search_tf_0.setEditable(true);
        _search_reset_button_0 = new JButton();
        getSearchResetButton0().setText("Reset");
        getSearchResetButton0().setEnabled(false);
        getSearchResetButton0().setVisible(false);
        _search_range_tf_0 = makeRangeField(true);
        _search_range_panel_0 = makeRangePanel(_search_range_tf_0);
        final JPanel s_panel_1 = new JPanel(new BorderLayout());
        final JPanel s_panel_2 = new JPanel(new GridLayout(1, 2, 0, 0));
        s_panel_1.setBackground(getBackground());
        add(s_panel_1);
        add(_search_range_panel_0); // hidden unless the mode is "range"
        s_panel_2.setBackground(getBackground());
        add(s_panel_2);
        final KeyAdapter key_adapter = new KeyAdapter() {

            @Override
            public void keyReleased(final KeyEvent key_event) {
                if (isNonEditingKey(key_event.getKeyCode())) {
                    return; // navigation / autocomplete-popup keys don't change the query -> don't re-run the search
                }
                search0();
            }
        };
        final ActionListener action_listener = new ActionListener() {

            @Override
            public void actionPerformed(final ActionEvent e) {
                getSearchTextField0().setText("");
                _search_range_tf_0.setText("");
                // route through search0() so the empty box clears its found set + labels AND the combine state is
                // reconciled (restore box B's independent highlight, drop _search_was_combined, hide the Combine row)
                search0();
            }
        };
        _search_reset_button_0.addActionListener(action_listener);
        _search_tf_0.addKeyListener(key_adapter);
        _search_autocomplete_0 = new SearchValueAutocomplete(_search_tf_0, () -> autocompleteValues(true),
                () -> currentSearchMode(true),
                () -> (_search_case_sensitive_cb != null) && _search_case_sensitive_cb.isSelected(), this::search0);
        addJTextField(_search_tf_0, s_panel_1);
        s_panel_2.add(_search_found_label_0);
        addJButton(_search_reset_button_0, s_panel_2);
    }

    void setupSearchTools1() {
        final JLabel search_label = new JLabel("Search (B):");
        bold(search_label);
        add(search_label);
        search_label.setToolTipText(SEARCH_TIP_TEXT);
        _search_field_1 = makeSearchFieldCombo(false);
        _search_mode_1 = makeSearchModeCombo(false);
        add(_search_field_1);
        add(_search_mode_1);
        _search_found_label_1 = new JLabel();
        getSearchFoundCountsLabel1().setVisible(false);
        bold(_search_found_label_1);
        _search_tf_1 = new JTextField(3);
        _search_tf_1.setToolTipText(SEARCH_TIP_TEXT);
        installTextUndo(_search_tf_1);
        _search_tf_1.setEditable(true);
        _search_reset_button_1 = new JButton();
        getSearchResetButton1().setText("Reset");
        getSearchResetButton1().setEnabled(false);
        getSearchResetButton1().setVisible(false);
        _search_range_tf_1 = makeRangeField(false);
        _search_range_panel_1 = makeRangePanel(_search_range_tf_1);
        final JPanel s_panel_1 = new JPanel(new BorderLayout());
        final JPanel s_panel_2 = new JPanel(new GridLayout(1, 2, 0, 0));
        s_panel_1.setBackground(getBackground());
        add(s_panel_1);
        add(_search_range_panel_1); // hidden unless the mode is "range"
        s_panel_2.setBackground(getBackground());
        add(s_panel_2);
        final KeyAdapter key_adapter = new KeyAdapter() {

            @Override
            public void keyReleased(final KeyEvent key_event) {
                if (isNonEditingKey(key_event.getKeyCode())) {
                    return; // navigation / autocomplete-popup keys don't change the query -> don't re-run the search
                }
                search1();
            }
        };
        final ActionListener action_listener = new ActionListener() {

            @Override
            public void actionPerformed(final ActionEvent e) {
                getSearchTextField1().setText("");
                _search_range_tf_1.setText("");
                // route through search1() so the empty box clears its found set + labels AND the combine state is
                // reconciled (restore box A's independent highlight, drop _search_was_combined, hide the Combine row)
                search1();
            }
        };
        _search_reset_button_1.addActionListener(action_listener);
        _search_tf_1.addKeyListener(key_adapter);
        _search_autocomplete_1 = new SearchValueAutocomplete(_search_tf_1, () -> autocompleteValues(false),
                () -> currentSearchMode(false),
                () -> (_search_case_sensitive_cb != null) && _search_case_sensitive_cb.isSelected(), this::search1);
        addJTextField(_search_tf_1, s_panel_1);
        s_panel_2.add(_search_found_label_1);
        addJButton(_search_reset_button_1, s_panel_2);
    }

    /** The "◀  k / N  ▶" step-through row: jumps the viewport from hit to hit. Hidden until a search finds
     *  something ({@link #updateSearchHitNavigation()} shows it). Mirrors the View-menu Find Next/Previous. */
    void setupSearchNavigation() {
        _search_prev_button = makeSearchNavButton("◀", "Center the previous search hit in the view (⌘⇧G)",
                -1);
        _search_next_button = makeSearchNavButton("▶", "Center the next search hit in the view (⌘G)", 1);
        _search_nav_label = new JLabel("", javax.swing.SwingConstants.CENTER);
        bold(_search_nav_label);
        _search_nav_label.setToolTipText("Position among the search hits");
        _search_nav_panel = new JPanel(new BorderLayout());
        _search_nav_panel.setBackground(getBackground());
        _search_nav_panel.add(_search_prev_button, BorderLayout.WEST);
        _search_nav_panel.add(_search_nav_label, BorderLayout.CENTER);
        _search_nav_panel.add(_search_next_button, BorderLayout.EAST);
        _search_nav_panel.setVisible(false);
        add(_search_nav_panel);
    }

    private JButton makeSearchNavButton(final String glyph, final String tip, final int dir) {
        final JButton b = new JButton(glyph);
        b.setFocusPainted(false);
        bold(b);
        b.setMargin(new Insets(2, 10, 2, 10)); // roomy enough to match the sibling zoom buttons' height
        b.setToolTipText(tip);
        b.addActionListener(new ActionListener() {

            @Override
            public void actionPerformed(final ActionEvent e) {
                stepSearchHit(dir);
            }
        });
        return b;
    }

    /** Test hook: is the "k / N" step-through row currently shown? */
    boolean isSearchNavVisibleForTest() {
        return (_search_nav_panel != null) && _search_nav_panel.isVisible();
    }

    /** Test hook: the current "k / N" navigator text (empty string if the row was never built). */
    String getSearchNavLabelForTest() {
        return (_search_nav_label == null) ? "" : _search_nav_label.getText();
    }

    /** Test hook: the navigator row's laid-out height (0 when hidden/collapsed by the GridBag). Call after forcing
     *  a layout pass -- the revalidate() in updateSearchHitNavigation is otherwise applied asynchronously. */
    int getSearchNavPanelHeightForTest() {
        return (_search_nav_panel == null) ? 0 : _search_nav_panel.getHeight();
    }

    /** Advances to the next (dir=+1) or previous (dir=-1) search hit and re-labels the navigator. */
    void stepSearchHit(final int dir) {
        final TreePanel tp = getCurrentTreePanel();
        if (tp != null) {
            tp.stepToFoundNode(dir);
        }
    }

    /** Refreshes the "k / N" navigator (label text + row visibility) from the current tree's hit set. Cheap when
     *  there is no active search (no hits -> row hidden). Revalidates only when the row actually appears/disappears
     *  -- a bare setVisible() on this GridBag row would otherwise not be laid out until some later event (mirrors
     *  updateDataCheckboxVisibility). */
    void updateSearchHitNavigation() {
        if (_search_nav_panel == null) {
            return;
        }
        final TreePanel tp = getCurrentTreePanel();
        final int count = (tp == null) ? 0 : tp.getSearchHitCount();
        final boolean show = count > 0;
        if (show) {
            final int idx = tp.getSearchHitIndex();
            // clamp: an out-of-band found-set shrink can leave the index past the end until the next step
            final String pos = ((idx < 0) || (idx >= count)) ? "–" : String.valueOf(idx + 1);
            _search_nav_label.setText(pos + " / " + count);
        }
        if (_search_nav_panel.isVisible() != show) {
            _search_nav_panel.setVisible(show);
            revalidate();
            repaint();
        }
        // keep the prominent menu-bar "Found / Selected: N" counter in sync (this method is the single choke point
        // every found-set change funnels through: search, reset, manual selection, prune, undo, tab change)
        final MainFrame mf = getMainFrame();
        if (mf != null) {
            mf.updateFoundSelectedCounter();
        }
    }

    /**
     * Fit entire tree into window.
     */
    void showWhole() {
        if ((_mainpanel.getCurrentScrollPane() == null)
                || _mainpanel.getCurrentTreePanel().getPhylogeny().isEmpty()) {
            return;
        }
        finishSmoothMove();
        getCurrentTreePanel().fitRanWhileLifted();
        getCurrentTreePanel().setFitOwed(false); // this is it
        getCurrentTreePanel().updateSetOfCollapsedExternalNodes();
        displayedPhylogenyMightHaveChanged(true);
        _mainpanel.getCurrentTreePanel().updateOvSettings();
        _mainpanel.getCurrentTreePanel().validate();
        _mainpanel.validate();
        if (_mainpanel.deferFitUntilSized()) {
            return;
        }
        // radial "fit to window": re-fit the square radial canvas to the viewport (zoom back to whole), BEFORE
        // the layout that measures against it: the unrooted branches were scaled to the canvas of the pass before
        final PHYLOGENY_GRAPHICS_TYPE gt = _mainpanel.getCurrentTreePanel().getPhylogenyGraphicsType();
        if ((gt == PHYLOGENY_GRAPHICS_TYPE.CIRCULAR) || (gt == PHYLOGENY_GRAPHICS_TYPE.UNROOTED)) {
            _mainpanel.getCurrentTreePanel().fitRadialTo(_mainpanel.getSizeOfViewport().width,
                    _mainpanel.getSizeOfViewport().height);
        }
        _mainpanel.getCurrentTreePanel().calcParametersForPainting(_mainpanel.getSizeOfViewport().width,
                _mainpanel.getSizeOfViewport().height);
        _mainpanel.getCurrentTreePanel().resetPreferredSize();
        _mainpanel.adjustJScrollPane();
        _mainpanel.getCurrentTreePanel().repaint();
        _mainpanel.getCurrentTreePanel().validate();
        _mainpanel.validate();
        if ((gt == PHYLOGENY_GRAPHICS_TYPE.CIRCULAR) || (gt == PHYLOGENY_GRAPHICS_TYPE.UNROOTED)) {
            _mainpanel.getCurrentTreePanel().fitRadialTo(_mainpanel.getSizeOfViewport().width,
                    _mainpanel.getSizeOfViewport().height);
        }
        _mainpanel.getCurrentTreePanel().calcParametersForPainting(_mainpanel.getSizeOfViewport().width,
                _mainpanel.getSizeOfViewport().height);
        _mainpanel.getCurrentTreePanel().resetPreferredSize();
        _mainpanel.adjustJScrollPane();
        _mainpanel.getCurrentTreePanel().repaint();
        _mainpanel.getCurrentTreePanel().updateOvSizes();
    }

    /**
     * Fits the tree to the viewport in the horizontal direction only (so e.g. newly-shown domain
     * architectures become visible), leaving the vertical zoom untouched -- unlike {@link #showWhole()},
     * which re-fits both directions. Works by passing the tree's current vertical extent as the height
     * to {@code calcParametersForPainting()}, which derives the y-distance from it, so the y-distance
     * is left unchanged while the x-direction is re-fitted to the viewport width.
     */
    void fitWidth() {
        if ((_mainpanel.getCurrentScrollPane() == null)
                || _mainpanel.getCurrentTreePanel().getPhylogeny().isEmpty()) {
            return;
        }
        final TreePanel tp = getCurrentTreePanel();
        tp.updateSetOfCollapsedExternalNodes();
        displayedPhylogenyMightHaveChanged(true); // recalc longest-ext-node info (e.g. now with domains)
        tp.updateOvSettings();
        tp.validate();
        _mainpanel.validate();
        tp.resetPreferredSize();
        final int keep_height = tp.getPreferredSize().height; // the current vertical extent
        tp.calcParametersForPainting(_mainpanel.getSizeOfViewport().width, keep_height);
        tp.resetPreferredSize();
        _mainpanel.adjustJScrollPane();
        tp.repaint();
        tp.validate();
        _mainpanel.validate();
        // second pass: a vertical scrollbar may have appeared/disappeared, changing the usable width
        tp.calcParametersForPainting(_mainpanel.getSizeOfViewport().width, keep_height);
        tp.resetPreferredSize();
        _mainpanel.adjustJScrollPane();
        tp.repaint();
        tp.updateOvSizes();
    }

    /** The vertical-orientation analog of {@link #fitWidth()}: fit the depth (branch-length) axis -- which is drawn
     *  vertically in a root-top/bottom tree -- to the window HEIGHT, keeping the current horizontal (tip-spread)
     *  zoom. (calcParametersForPainting swaps the depth/breadth budgets in a vertical orientation, so this is the
     *  transpose of fitWidth.) */
    void fitHeight() {
        if ((_mainpanel.getCurrentScrollPane() == null)
                || _mainpanel.getCurrentTreePanel().getPhylogeny().isEmpty()) {
            return;
        }
        final TreePanel tp = getCurrentTreePanel();
        tp.updateSetOfCollapsedExternalNodes();
        displayedPhylogenyMightHaveChanged(true);
        tp.updateOvSettings();
        tp.validate();
        _mainpanel.validate();
        tp.resetPreferredSize();
        // the current breadth (tip-spread) extent WITHOUT the tilted-label diagonal allowance that resetPreferredSize
        // adds to the preferred width -- feeding the padded width back would grow the breadth zoom on every press
        final int keep_width = tp.logicalBreadthExtent();
        tp.calcParametersForPainting(keep_width, _mainpanel.getSizeOfViewport().height);
        tp.resetPreferredSize();
        _mainpanel.adjustJScrollPane();
        tp.repaint();
        tp.validate();
        _mainpanel.validate();
        // second pass: a horizontal scrollbar may have appeared/disappeared, changing the usable height
        tp.calcParametersForPainting(keep_width, _mainpanel.getSizeOfViewport().height);
        tp.resetPreferredSize();
        _mainpanel.adjustJScrollPane();
        tp.repaint();
        tp.updateOvSizes();
    }

    private boolean isVerticalOrientation() {
        final TreePanel tp = getCurrentTreePanel();
        if (tp != null) {
            return tp.isVerticalOrientation();
        }
        // no tree open: derive from the shared defaults, as isRadialLayout does
        final Options o = getOptions();
        return (o != null) && isRectangularFamily(o.getPhylogenyGraphicsType())
                && ((o.getTreeOrientation() == Options.TREE_ORIENTATION.ROOT_TOP)
                        || (o.getTreeOrientation() == Options.TREE_ORIENTATION.ROOT_BOTTOM));
    }

    /** Whether the view is radial. With no tree open there is no TreePanel to ask, so the shared default
     *  (what a tree would open AS) answers -- otherwise the zoom row simply would not switch when the user
     *  clicks a layout button in an empty window. */
    private boolean isRadialLayout() {
        final TreePanel tp = getCurrentTreePanel();
        if (tp != null) {
            return tp.isRadialLayout();
        }
        final Options.PHYLOGENY_GRAPHICS_TYPE t = (getOptions() == null) ? null
                : getOptions().getPhylogenyGraphicsType();
        return (t == Options.PHYLOGENY_GRAPHICS_TYPE.CIRCULAR) || (t == Options.PHYLOGENY_GRAPHICS_TYPE.UNROOTED);
    }

    /**
     * Keeps the P/A BUTTONS honest in the radial layouts without losing the tab's choice: the button shows what the
     * layout DRAWS. While a tab is unrooted a stored ALIGNED shows as "P" (unrooted cannot align); while it is
     * circular a stored UNALIGNED shows as "A" (every circular phylogram is aligned, on the ring). The tab's STORED
     * display type is deliberately left alone -- the store is the memory, the button is only the override -- so the
     * user's choice comes straight back the moment the tab returns to a rectangular layout. Writing the fallback
     * into the store instead would silently convert a deliberate choice for good.
     * <p>
     * Safe against the paint path: {@code isDrawPhylogram()} reads the store, and both A and P are phylogram
     * flavours there, so it answers the same either way; whether circular labels ride the ring is decided by the
     * layout ({@code TreePanel.circularLabelsOnRing()}), not by the button.
     */
    private void showPhylogramAsDrawn() {
        final int tab = getMainPanel().getCurrentTabIndex();
        if ((tab < 0) || (tab >= getTreeDisplayTypes().size())) {
            return;
        }
        final Options.PHYLOGENY_DISPLAY_TYPE stored = getTreeDisplayType(tab);
        // setSelected fires no ActionListener, so neither branch touches the per-tab store or the global default
        if (stored == Options.PHYLOGENY_DISPLAY_TYPE.ALIGNED_PHYLOGRAM) {
            (isUnrootedLayout() ? getDisplayAsUnalignedPhylogramRb() : getDisplayAsAlignedPhylogramRb()).setSelected(true);
        } else if (stored == Options.PHYLOGENY_DISPLAY_TYPE.UNALIGNED_PHYLOGRAM) {
            (isCircularLayout() ? getDisplayAsAlignedPhylogramRb() : getDisplayAsUnalignedPhylogramRb()).setSelected(true);
        }
    }

    /** The CIRCULAR layout specifically: radial, and able to align its labels -- on the outer ring, always. */
    private boolean isCircularLayout() {
        return isRadialLayout() && !isUnrootedLayout();
    }

    /** The UNROOTED layout specifically (circular is radial too, but it CAN align its labels, on the outer ring). */
    private boolean isUnrootedLayout() {
        final TreePanel tp = getCurrentTreePanel();
        if (tp != null) {
            return tp.getPhylogenyGraphicsType() == Options.PHYLOGENY_GRAPHICS_TYPE.UNROOTED;
        }
        return (getOptions() != null)
                && (getOptions().getPhylogenyGraphicsType() == Options.PHYLOGENY_GRAPHICS_TYPE.UNROOTED);
    }

    // A zoom re-centers the scroll bar of the SCREEN axis it changes. The depth (x) axis is drawn horizontally
    // normally but VERTICALLY in a vertical orientation, and the breadth (y) axis is the other way round -- so the
    // zoom methods must pick the scroll bar by orientation, else zooming re-centers the wrong axis (or not at all).
    private JScrollBar depthScrollBar() {
        return isVerticalOrientation() ? getMainPanel().getCurrentScrollPane().getVerticalScrollBar()
                : getMainPanel().getCurrentScrollPane().getHorizontalScrollBar();
    }

    private JScrollBar breadthScrollBar() {
        return isVerticalOrientation() ? getMainPanel().getCurrentScrollPane().getHorizontalScrollBar()
                : getMainPanel().getCurrentScrollPane().getVerticalScrollBar();
    }

    /** Whatever changes the tree or fits the view first ends a zoom or rotation still being shown in frames. */
    private void finishSmoothMove() {
        if ((_mainpanel != null) && (_mainpanel.getCurrentTreePanel() != null)) {
            _mainpanel.getCurrentTreePanel().finishSmoothMove();
        }
    }

    /** A zoom by a factor and the depth axis's correction factor. */
    private interface ZoomBy {

        void zoom(float factor, float x_correction_factor);
    }

    /** A zoom button's step: the factor's part for a part of the step ({@code pow(f, 1)} is f, to the digit). */
    static final double RADIAL_BUTTON_ZOOM_POWER = 0.7;

    private void buttonZoom(final ActionEvent e, final ZoomBy zoom, final float factor, final float x_correction_factor) {
        // A radial tree grows both ways with its one diameter, a rectangular one along the button's axis only, so
        // the same factor looked faster there. The radial step is the factor to the power RADIAL_BUTTON_ZOOM_POWER:
        // the root (0.5: as much more area a step as in rectangular) was "a TINY bit too slow" (Christian,
        // 2026-12-19), the factor itself too fast (2026-12-18).
        final double f = isRadialLayout() ? Math.pow(factor, RADIAL_BUTTON_ZOOM_POWER) : factor;
        buttonMove(e, false, part -> {
            zoom.zoom((float) Math.pow(f, part), (float) Math.pow(x_correction_factor, part));
            displayedViewChanged();
        });
    }

    /**
     * A zoom or rotate button's step, in in-between frames when the user pressed it ({@link TreePanel#moveView}): a
     * press slows into its end; the steps of a button held down, one every {@link TreePanel#SMOOTH_REPEAT_MS}, each
     * take that long at one speed, so the tree glides.
     */
    private void buttonMove(final ActionEvent e, final boolean rotation, final TreePanel.ViewMove move) {
        final TypomaticJButton button = (e.getSource() instanceof TypomaticJButton) ? (TypomaticJButton) e.getSource() : null;
        final boolean repeat = (button != null) && button.isFiringRepeat();
        final TreePanel tp = getMainPanel().getCurrentTreePanel();
        if (!repeat && (button != null) && tp.heldMoveUnderWay()) {
            // While the button's chain of steps runs, an action that is not a repeat is its release -- the step under
            // way runs to its end, and that is all -- or the look and feel's extra one when the button lost the
            // keyboard focus to the tree (see TypomaticJButton.isHeldDown): neither is another step.
            if (!button.isHeldDown()) {
                tp.endHeldMove();
            }
            return;
        }
        tp.moveView(move, rotation, repeat || ((button != null) && button.isHandlingMouse()),
                    repeat ? TreePanel.SMOOTH_REPEAT_MS : TreePanel.SMOOTH_MS, repeat,
                    repeat ? button::isHeldDown : null);
    }

    /** One zoom, as the buttons and keys ask for it: the zoom, then what follows the view. */
    void zoomStep(final Runnable zoom) {
        getMainPanel().getCurrentTreePanel().finishSmoothMove();
        getMainPanel().getCurrentTreePanel().asOneZoomStep(() -> {
            zoom.run();
            displayedViewChanged();
        });
    }

    // Screen-oriented zoom: the buttons/keyboard/wheel are labeled by SCREEN direction (X = horizontal, Y =
    // vertical). In a vertical orientation the tree's depth/breadth axes are swapped on screen, so "screen X"
    // (horizontal) drives the tip-spread (the zoomY methods) and "screen Y" (vertical) drives the depth (zoomX).
    // The correction factor is only consumed by the depth (zoomX) path.
    void zoomInScreenX(final float factor, final float x_correction_factor) {
        if (isVerticalOrientation()) {
            zoomInY(factor);
        } else {
            zoomInX(factor, x_correction_factor);
        }
    }

    void zoomOutScreenX(final float factor, final float x_correction_factor) {
        if (isVerticalOrientation()) {
            zoomOutY(factor);
        } else {
            zoomOutX(factor, x_correction_factor);
        }
    }

    void zoomInScreenY(final float factor, final float x_correction_factor) {
        if (isVerticalOrientation()) {
            zoomInX(factor, x_correction_factor);
        } else {
            zoomInY(factor);
        }
    }

    void zoomOutScreenY(final float factor, final float x_correction_factor) {
        if (isVerticalOrientation()) {
            zoomOutX(factor, x_correction_factor);
        } else {
            zoomOutY(factor);
        }
    }

    /** Test hook: the fit-family glyph the fit button currently carries, or null when it shows text ("L" radial). */
    ControlButtonIcon.Kind getFitButtonIconKind() {
        final JButton b = _fit_width;
        return ((b != null) && (b.getIcon() instanceof ControlButtonIcon))
                ? ((ControlButtonIcon) b.getIcon()).getKind() : null;
    }

    // Test hooks for the layout-aware zoom-cluster relabeling (see updateZoomButtonsForLayout): expose the buttons
    // so a test can read their text/enabled state and drive a real doClick gesture through actionPerformed.
    JButton getZoomInXButtonForTest()  { return _zoom_in_x; }
    JButton getZoomOutXButtonForTest() { return _zoom_out_x; }
    JButton getZoomInYButtonForTest()  { return _zoom_in_y; }
    JButton getZoomOutYButtonForTest() { return _zoom_out_y; }
    JButton getExpandButtonForTest()   { return _expand_y; }
    JButton getFitWidthButtonForTest() { return _fit_width; }
    JButton uncollapseAllButtonForTest() { return _uncollapse_all; }

    /** Keeps the zoom-cluster buttons in sync with the current LAYOUT. Three cases:
     *  <ul>
     *  <li><b>Radial</b> (circular/unrooted): the two zoom axes collapse to one (both drive the single radial
     *  diameter since 0.11.9), so Y+/Y- become a plain +/- zoom and the now-redundant X-/X+ become rotate
     *  counter-clockwise / clockwise (the same {@code setStartingAngle} path as the S/A keys). "E" (vertical
     *  label spacing) does nothing in a fan so it is greyed out, and "W" (fit-width) -- redundant with "F" (fit
     *  &amp; center) radially -- becomes a node-label-direction flip (horizontal &lt;-&gt; radial, the "Radial
     *  Labels" setting).</li>
     *  <li><b>Vertical</b> (root-top/bottom rectangular): "W" becomes "H" (fit-height) and the E tooltip
     *  describes the now-horizontal tip spacing; the X/Y labels stay screen-relative (their actions flip at
     *  click time via the screen-oriented zoom helpers).</li>
     *  <li><b>Horizontal</b> (default rectangular): the plain X+/X-/Y+/Y-/E/W labels.</li>
     *  </ul>
     *  Call whenever the layout may have changed (panel build, tab change, Type change, Settings apply, Reset). */
    void updateZoomButtonsForLayout() {
        final boolean radial = isRadialLayout();
        final boolean vertical = isVerticalOrientation();
        if (_zoom_in_y != null) {
            _zoom_in_y.setText(radial ? "+" : "Y+");
            _zoom_in_y.setToolTipText(radial ? "Zoom in [mouse wheel, +, or Alt+Up]"
                    : "Zoom in vertically [Alt+Up or Shift+mousewheel]");
        }
        if (_zoom_out_y != null) {
            _zoom_out_y.setText(radial ? "-" : "Y-");
            _zoom_out_y.setToolTipText(radial ? "Zoom out [mouse wheel, -, or Alt+Down]"
                    : "Zoom out vertically [Alt+Down or Shift+mousewheel]");
        }
        // In a radial layout these two become ROTATE, and rotation is a picture rather than a word: the button
        // shows a glyph there and its X+/X- text everywhere else (a button can carry only one of the two, so the
        // unused one is cleared -- leaving stale text beside an icon is the classic bug here).
        if (_zoom_in_x != null) {
            setIconOrText(_zoom_in_x, radial ? controlIcon(ControlButtonIcon.Kind.ROTATE_CW) : null, "X+");
            describe(_zoom_in_x, radial ? "Rotate clockwise [S or Shift+mousewheel]"
                    : "Zoom in horizontally [Alt+Right or Shift+Alt+mousewheel]");
        }
        if (_zoom_out_x != null) {
            setIconOrText(_zoom_out_x, radial ? controlIcon(ControlButtonIcon.Kind.ROTATE_CCW) : null, "X-");
            describe(_zoom_out_x, radial ? "Rotate counter-clockwise [A or Shift+mousewheel]"
                    : "Zoom out horizontally [Alt+Left or Shift+Alt+mousewheel]");
        }
        if (_expand_y != null) {
            _expand_y.setEnabled(!radial);
            // like the fit button, the expand glyph turns with the orientation: the label ROWS it spreads apart
            // run vertically in root-left, horizontally in root-top/bottom (in radial it is disabled and fades)
            _expand_y.setIcon(controlIcon(vertical ? ControlButtonIcon.Kind.EXPAND_HORIZONTAL
                    : ControlButtonIcon.Kind.EXPAND_VERTICAL));
            describe(_expand_y, radial
                    ? "Expand to fit labels: not available in radial (circular/unrooted) display"
                    : (vertical
                            ? "Expand the tree horizontally so labels do not overlap at the current font size [Alt+E]"
                            : "Expand the tree in vertical direction so labels do not overlap at the current font size [Alt+E]"));
        }
        if (_fit_width != null) {
            if (radial) {
                // In radial this button is the node-label-direction flip -- a different verb entirely, so it
                // does NOT wear the fit family's window-frame. Like the theme toggle, it shows the state it
                // will switch TO: labels riding the spoke while they are horizontal, and vice versa.
                setIconOrText(_fit_width, controlIcon(radialLabelsSelected() ? ControlButtonIcon.Kind.LABELS_HORIZONTAL
                        : ControlButtonIcon.Kind.LABELS_RADIAL), null);
                describe(_fit_width, labelDirectionButtonTooltip());
            }
            else {
                // the frame's shape carries the axis: landscape + horizontal arrows for fit-WIDTH, portrait +
                // vertical arrows for fit-HEIGHT (the vertical orientations)
                setIconOrText(_fit_width, controlIcon(vertical ? ControlButtonIcon.Kind.FIT_HEIGHT
                        : ControlButtonIcon.Kind.FIT_WIDTH), null);
                describe(_fit_width, vertical
                        ? "Fit the tree to the window height, keeping the current horizontal zoom [Alt+W]"
                        : "Fit the tree to the window width, keeping the current vertical zoom [Alt+W]");
            }
        }
    }

    /** The state-reflecting tooltip for the radial "L" (label-direction flip) button. Null-guarded like the
     *  glyph selection it accompanies -- the two must agree even before the options are wired up. */
    private String labelDirectionButtonTooltip() {
        return "Node labels: " + (radialLabelsSelected() ? "radial" : "horizontal") + "; click to flip [Alt+W]";
    }

    /** Whether the node labels currently ride the spoke (RADIAL) rather than staying upright. */
    private boolean radialLabelsSelected() {
        return (getOptions() != null)
                && (getOptions().getNodeLabelDirection() == Options.NODE_LABEL_DIRECTION.RADIAL);
    }

    /** Flips the node-label direction (horizontal &lt;-&gt; radial) from the radial "L" button, reusing the same
     *  Settings-checkbox path so the option, its menu/dialog state, persistence and Reset stay in sync, then
     *  refreshes the button's state tooltip. Package-visible so the Alt+W keyboard shortcut (TreePanel) drives the
     *  same flip in a radial layout, matching the button. */
    void toggleNodeLabelDirection() {
        getMainPanel().getMainFrame().toggleRadialLabelDirection();
        updateZoomButtonsForLayout();
    }

    void showWholeAll() {
        if (_mainpanel.deferFitUntilSized()) {
            return;
        }
        for (final TreePanel tree_panel : _mainpanel.getTreePanels()) {
            if (tree_panel != null) {
                tree_panel.validate();
                if (tree_panel.isRadialLayout()) {
                    // showWhole refits only the current tab; a radial tab laid out unsized keeps the fallback diameter
                    tree_panel.fitRadialTo(_mainpanel.getSizeOfViewport().width, _mainpanel.getSizeOfViewport().height);
                }
                tree_panel.calcParametersForPainting(_mainpanel.getSizeOfViewport().width,
                        _mainpanel.getSizeOfViewport().height);
                tree_panel.resetPreferredSize();
                tree_panel.repaint();
            }
        }
    }

    void tabChanged() {
        if (getMainPanel().getTabbedPane().getTabCount() > 0) {
            // P/A/C (phylogram/cladogram) apply in every layout that can honor branch lengths -- CIRCULAR renders a
            // real phylogram since 0.11.7 (isCircularPhylogram), UNROOTED always has -- so enable on branch-length
            // presence alone and PRESERVE the tab's chosen display type (the old "&& != CIRCULAR" branch force-disabled
            // the radios AND silently forced CLADOGRAM whenever a branch-length tree was viewed circular).
            // Re-seed the tab's OWN stored choice FIRST, then work out what is enabled for it. The other order
            // reads the P/A/C buttons while they still hold the PREVIOUS tab's selection, so the "A is dead in
            // unrooted" rule below would judge (and overwrite) the incoming tab by the outgoing tab's state.
            if (getCurrentTreePanel().isPhyHasBranchLengths()) {
                setTreeDisplayType(getTreeDisplayType(getMainPanel().getCurrentTabIndex()));
                setDrawPhylogramEnabled(true);
            } else {
                setTreeDisplayType(Options.PHYLOGENY_DISPLAY_TYPE.CLADOGRAM);
                setDrawPhylogramEnabled(false);
            }
            getMainPanel().getMainFrame()
                    .setSelectedTypeInTypeMenu(getMainPanel().getCurrentTreePanel().getPhylogenyGraphicsType());
            getMainPanel().getMainFrame().syncMatrixColumnOrderMenu(); // View > Order Matrix Columns is per tab too
            // per-tab view state: re-seed the SHARED widgets from whichever tab is now current, so a control
            // never shows (or applies) another tab's value
            reseedDisplayDataFromCurrentTab();
            syncLayoutButtons(); // style AND orientation are per-tab, so the layout row follows the tab
            // re-seed a left-open modeless Settings dialog's per-tab controls (tree style, palette, Time Axis) so it
            // reflects the now-current tab -- AFTER the Type-menu radios above are synced (the tree-style reseeder
            // reads them)
            getMainPanel().getMainFrame().refreshOpenSettingsDialog();
            updateZoomButtonsForLayout(); // relabel the zoom cluster for the current (possibly persisted) layout
            getMainPanel().getCurrentTreePanel().updateSubSuperTreeButton();
            getMainPanel().getCurrentTreePanel().updateButtonToUncollapseAll();
            getMainPanel().getControlPanel().updateDomainStructureEvaluethresholdDisplay();
            updateDataCheckboxVisibility(true);
            populateColorByPropertyBox();
            populateSizeByPropertyBox();
            populateAncestralPieBox();
            populateBranchLengthsControl();
            // run the searches AFTER the field selectors are rebuilt for this tab's tree, so the highlight reflects
            // the field the combo now shows (not the previous tab's field).
            reRunSearches();
            if (getMainPanel().getMainFrame() != null) {
                getMainPanel().getMainFrame().updateEditMenu(); // undo history is per-tab
            }
            getMainPanel().getCurrentTreePanel().repaint();
        }
        else if (getMainPanel().getMainFrame() != null) {
            getMainPanel().getMainFrame().updateEditMenu(); // last tab closed -> disable Undo/Redo
        }
    }

    /**
     * Uncollapse all nodes.
     */
    final void uncollapseAll(final TreePanel tp) {
        final Phylogeny t = tp.getPhylogeny();
        if ((t != null) && !t.isEmpty()) {
            // Guard only the CHECKPOINT: the button must still re-fit the view (showWhole below) on an already
            // expanded tree, as it always has -- it is only the undo entry that would be a no-op.
            if (TreePanel.hasCollapsedNodeIn(t.getRoot())) {
                tp.pushUndoCheckpoint("Uncollapse All"); // display state, but it lives on the tree -> snapshot restores it
            }
            for (final PhylogenyNodeIterator iter = t.iteratorPreorder(); iter.hasNext(); ) {
                final PhylogenyNode node = iter.next();
                node.setCollapse(false);
            }
            tp.resetNodeIdToDistToLeafMap();
            tp.updateSetOfCollapsedExternalNodes();
            t.recalculateNumberOfExternalDescendants(false);
            tp.setNodeInPreorderToNull();
            t.clearHashIdToNodeMap();
            showWhole();
        }
    }

    final void updateDomainStructureEvaluethresholdDisplay() {
        if (_domain_structure_evalue_thr_tf != null) {
            _domain_structure_evalue_thr_tf.setText(
                    "10" + toSuperscript(getMainPanel().getCurrentTreePanel().getDomainStructureEvalueThresholdExp()));
        }
    }

    /** Renders an integer exponent using Unicode superscript glyphs, e.g. -3 becomes "⁻³". */
    private static String toSuperscript(final int exponent) {
        final char[] superscript_digits = { '⁰', '¹', '²', '³', '⁴', '⁵', '⁶',
                '⁷', '⁸', '⁹' };
        final StringBuilder sb = new StringBuilder();
        if (exponent < 0) {
            sb.append('⁻'); // superscript minus
        }
        for (final char digit : Integer.toString(Math.abs(exponent)).toCharArray()) {
            sb.append(superscript_digits[digit - '0']);
        }
        return sb.toString();
    }

    /** Radial zoom: scale the single radial-canvas diameter (decoupled from the rectangular x/y-distance), keeping the
     *  relative scroll position on both axes so the zoom stays roughly centred. Returns true when it handled a radial
     *  layout (so the caller returns), false otherwise. Every radial zoom gesture (X/Y buttons + wheel) routes here. */
    private boolean zoomRadial(final TreePanel tp, final float factor) {
        final PHYLOGENY_GRAPHICS_TYPE t = tp.getPhylogenyGraphicsType();
        if ((t != PHYLOGENY_GRAPHICS_TYPE.CIRCULAR) && (t != PHYLOGENY_GRAPHICS_TYPE.UNROOTED)) {
            return false;
        }
        final JScrollBar hsb = getMainPanel().getCurrentScrollPane().getHorizontalScrollBar();
        final JScrollBar vsb = getMainPanel().getCurrentScrollPane().getVerticalScrollBar();
        final double hc = (hsb.getMaximum() - hsb.getMinimum()) / (hsb.getValue() + (hsb.getVisibleAmount() / 2.0));
        final double vc = (vsb.getMaximum() - vsb.getMinimum()) / (vsb.getValue() + (vsb.getVisibleAmount() / 2.0));
        tp.multiplyRadialDiameter(factor);
        // recompute the layout params against the NEW diameter -- the domain/label reservation and the label truncation
        // are radialDiameter-based (the radial domain-track width is NOT: once set it stays, so a radial zoom keeps the
        // tracks' pixel width) and are set only here, so
        // without this an incremental +/- zoom leaves them stale (domains sized for the old diameter -> clip/misalign)
        tp.calcParametersForPainting(getMainPanel().getSizeOfViewport().width, getMainPanel().getSizeOfViewport().height);
        getMainPanel().adjustJScrollPane();
        tp.resetPreferredSize();
        getMainPanel().getCurrentScrollPane().getViewport().validate();
        if (hc > 0) {
            hsb.setValue(ForesterUtil.roundToInt(((hsb.getMaximum() - hsb.getMinimum()) / hc)
                    - (hsb.getVisibleAmount() / 2.0)));
        }
        if (vc > 0) {
            vsb.setValue(ForesterUtil.roundToInt(((vsb.getMaximum() - vsb.getMinimum()) / vc)
                    - (vsb.getVisibleAmount() / 2.0)));
        }
        tp.resetPreferredSize();
        tp.updateOvSizes();
        return true;
    }

    final void zoomInX(final float factor, final float x_correction_factor) {
        final JScrollBar sb = depthScrollBar();
        final TreePanel treepanel = getMainPanel().getCurrentTreePanel();
        if (zoomRadial(treepanel, factor)) {
            return;
        }
        treepanel.multiplyUrtFactor(1f);
        if ((treepanel.getPhylogenyGraphicsType() == PHYLOGENY_GRAPHICS_TYPE.CIRCULAR)
                || (treepanel.getPhylogenyGraphicsType() == PHYLOGENY_GRAPHICS_TYPE.UNROOTED)
                || isDrawPhylogram(getMainPanel().getCurrentTabIndex())
                || (getOptions().getCladogramType() == CLADOGRAM_TYPE.NON_LINED_UP)) {
            final double x = (sb.getMaximum() - sb.getMinimum())
                    / (sb.getValue() + (sb.getVisibleAmount() / 2.0));
            treepanel.setXdistance((treepanel.getXdistance() * factor));
            treepanel.setXcorrectionFactor((treepanel.getXcorrectionFactor() * x_correction_factor));
            getMainPanel().adjustJScrollPane();
            treepanel.resetPreferredSize();
            getMainPanel().getCurrentScrollPane().getViewport().validate();
            sb.setValue(ForesterUtil
                    .roundToInt(((sb.getMaximum() - sb.getMinimum()) / x) - (sb.getVisibleAmount() / 2.0)));
        } else {
            final int x = sb.getMaximum() - sb.getMinimum() - sb.getVisibleAmount() - sb.getValue();
            treepanel.setXdistance((treepanel.getXdistance() * factor));
            treepanel.setXcorrectionFactor((treepanel.getXcorrectionFactor() * x_correction_factor));
            getMainPanel().adjustJScrollPane();
            treepanel.resetPreferredSize();
            getMainPanel().getCurrentScrollPane().getViewport().validate();
            sb.setValue(sb.getMaximum() - sb.getMinimum() - x - sb.getVisibleAmount());
        }
        treepanel.resetPreferredSize();
        treepanel.updateOvSizes();
    }

    /**
     * Expands the tree vertically just enough that leaf labels no longer overlap at the current
     * font size (so dynamic hiding is no longer needed and the "Dyna Hide" indicator clears on
     * the next repaint). Only ever expands -- if the tree is already spaced out enough, it is left
     * alone. Has no effect for the circular/unrooted layouts, where there are no vertical rows.
     */
    final void expandYToFitLabels() {
        final TreePanel treepanel = getMainPanel().getCurrentTreePanel();
        if ((treepanel == null) || (treepanel.getPhylogeny() == null) || treepanel.getPhylogeny().isEmpty()) {
            return;
        }
        final PHYLOGENY_GRAPHICS_TYPE t = treepanel.getPhylogenyGraphicsType();
        if ((t == PHYLOGENY_GRAPHICS_TYPE.CIRCULAR) || (t == PHYLOGENY_GRAPHICS_TYPE.UNROOTED)) {
            return;
        }
        final float target = TreePanelUtil.yDistanceToAvoidLabelOverlap(treepanel.getLargeFontHeight());
        if (treepanel.getYdistance() >= target) {
            return;
        }
        // expand grows the tip-spread (breadth) axis, which is drawn HORIZONTALLY in a vertical orientation, so
        // re-center the breadth scroll bar (vertical normally, horizontal when vertical) -- like the zoom methods
        final JScrollBar sb = breadthScrollBar();
        final double center = (sb.getMaximum() - sb.getMinimum()) / (sb.getValue() + (sb.getVisibleAmount() / 2.0));
        treepanel.setYdistance(target);
        getMainPanel().adjustJScrollPane();
        treepanel.resetPreferredSize();
        getMainPanel().getCurrentScrollPane().getViewport().validate();
        if (center > 0) {
            sb.setValue(ForesterUtil
                    .roundToInt(((sb.getMaximum() - sb.getMinimum()) / center) - (sb.getVisibleAmount() / 2.0)));
        }
        treepanel.resetPreferredSize();
        treepanel.updateOvSizes();
        treepanel.repaint();
    }

    final void zoomInY(final float factor) {
        final JScrollBar sb = breadthScrollBar();
        final TreePanel treepanel = getMainPanel().getCurrentTreePanel();
        if (zoomRadial(treepanel, factor)) {
            return;
        }
        treepanel.multiplyUrtFactor(1.1f);
        final double x = (sb.getMaximum() - sb.getMinimum()) / (sb.getValue() + (sb.getVisibleAmount() / 2.0));
        treepanel.setYdistance((treepanel.getYdistance() * factor));
        getMainPanel().adjustJScrollPane();
        treepanel.resetPreferredSize();
        getMainPanel().getCurrentScrollPane().getViewport().validate();
        sb.setValue(ForesterUtil
                .roundToInt(((sb.getMaximum() - sb.getMinimum()) / x) - (sb.getVisibleAmount() / 2.0)));
        treepanel.resetPreferredSize();
        treepanel.updateOvSizes();
    }

    final void zoomOutX(final float factor, final float x_correction_factor) {
        final TreePanel treepanel = getMainPanel().getCurrentTreePanel();
        if (zoomRadial(treepanel, factor)) {
            return;
        }
        treepanel.multiplyUrtFactor(1f);
        if ((treepanel.getXdistance() * factor) > 0.0) {
            final JScrollBar sb = depthScrollBar();
            if ((treepanel.getPhylogenyGraphicsType() == PHYLOGENY_GRAPHICS_TYPE.CIRCULAR)
                    || (treepanel.getPhylogenyGraphicsType() == PHYLOGENY_GRAPHICS_TYPE.UNROOTED)
                    || isDrawPhylogram(getMainPanel().getCurrentTabIndex())
                    || (getOptions().getCladogramType() == CLADOGRAM_TYPE.NON_LINED_UP)) {
                getMainPanel().adjustJScrollPane();
                treepanel.resetPreferredSize();
                getMainPanel().getCurrentScrollPane().getViewport().validate();
                final double x = (sb.getMaximum() - sb.getMinimum())
                        / (sb.getValue() + (sb.getVisibleAmount() / 2.0));
                treepanel.setXdistance((treepanel.getXdistance() * factor));
                treepanel.setXcorrectionFactor((treepanel.getXcorrectionFactor() * x_correction_factor));
                getMainPanel().adjustJScrollPane();
                treepanel.resetPreferredSize();
                getMainPanel().getCurrentScrollPane().getViewport().validate();
                sb.setValue(ForesterUtil.roundToInt(((sb.getMaximum() - sb.getMinimum()) / x)
                        - (sb.getVisibleAmount() / 2.0)));
            } else {
                final int x = sb.getMaximum() - sb.getMinimum() - sb.getVisibleAmount() - sb.getValue();
                treepanel.setXdistance(treepanel.getXdistance() * factor);
                treepanel.setXcorrectionFactor(treepanel.getXcorrectionFactor() * x_correction_factor);
                if (x > 0) {
                    getMainPanel().adjustJScrollPane();
                    treepanel.resetPreferredSize();
                    getMainPanel().getCurrentScrollPane().getViewport().validate();
                    sb.setValue(sb.getMaximum() - sb.getMinimum() - x - sb.getVisibleAmount());
                }
            }
            treepanel.resetPreferredSize();
            treepanel.updateOvSizes();
        }
    }

    private final boolean isDrawPhylogram(int currentTabIndex) {
        Options.PHYLOGENY_DISPLAY_TYPE t = getTreeDisplayType(currentTabIndex);
        return ((t == Options.PHYLOGENY_DISPLAY_TYPE.ALIGNED_PHYLOGRAM)
                | (t == Options.PHYLOGENY_DISPLAY_TYPE.UNALIGNED_PHYLOGRAM));
    }

    final void zoomOutY(final float factor) {
        final TreePanel treepanel = getMainPanel().getCurrentTreePanel();
        if (zoomRadial(treepanel, factor)) {
            return;
        }
        treepanel.multiplyUrtFactor(0.9f);
        if ((treepanel.getYdistance() * factor) > 0.0) {
            final JScrollBar sb = breadthScrollBar();
            final double x = (sb.getMaximum() - sb.getMinimum())
                    / (sb.getValue() + (sb.getVisibleAmount() / 2.0));
            treepanel.setYdistance((treepanel.getYdistance() * factor));
            getMainPanel().adjustJScrollPane();
            treepanel.resetPreferredSize();
            getMainPanel().getCurrentScrollPane().getViewport().validate();
            sb.setValue(ForesterUtil
                    .roundToInt(((sb.getMaximum() - sb.getMinimum()) / x) - (sb.getVisibleAmount() / 2.0)));
            treepanel.resetPreferredSize();
            treepanel.updateOvSizes();
        }
    }



    final public JCheckBox getUseBranchWidthsCb() {
        return _width_branches;
    }

    /** The current tab's STORED display type -- what the paint reads (isDrawPhylogram) and what a derived tab
     *  should inherit. Differs from {@link #getTreeDisplayType()} exactly where the radio cannot show the store: in
     *  unrooted a stored ALIGNED shows as P ("A" is greyed there), in circular a stored UNALIGNED shows as A ("P" is
     *  greyed there, since every circular phylogram aligns). Falls back to the radio when the tab has no store yet. */
    Options.PHYLOGENY_DISPLAY_TYPE getStoredTreeDisplayType() {
        final Options.PHYLOGENY_DISPLAY_TYPE stored = (getMainPanel() == null) ? null
                : treeDisplayTypeAt(getMainPanel().getCurrentTabIndex());
        return (stored != null) ? stored : getTreeDisplayType();
    }

    public Options.PHYLOGENY_DISPLAY_TYPE getTreeDisplayType() {
        if (_display_as_unaligned_phylogram_rb.isSelected()) {
            return Options.PHYLOGENY_DISPLAY_TYPE.UNALIGNED_PHYLOGRAM;
        } else if (_display_as_aligned_phylogram_rb.isSelected()) {
            return Options.PHYLOGENY_DISPLAY_TYPE.ALIGNED_PHYLOGRAM;
        }
        return Options.PHYLOGENY_DISPLAY_TYPE.CLADOGRAM;
    }

    /**
     * A small custom icon for the "order all" (ladderize) button: a vertical "root" spine with horizontal
     * branches whose lengths cascade, depicting a ladderized-tree silhouette in one of the two directions
     * (ascending vs descending). Painted in the ink {@link ControlButtonIcon#inkFor(Component)} picks, so it is
     * theme-aware (light/dark) and fades itself when the button is disabled -- FlatLaf only synthesizes a
     * disabled image for an ImageIcon, so a custom Icon that ignored the enabled state would keep painting at
     * full strength on a greyed-out button.
     */
    private static final class LadderizeIcon implements Icon {

        private final boolean _ascending;
        private final int     _size;

        LadderizeIcon(final boolean ascending, final int size) {
            _ascending = ascending;
            _size = size;
        }

        @Override
        public int getIconWidth() {
            return _size;
        }

        @Override
        public int getIconHeight() {
            return _size;
        }

        @Override
        public void paintIcon(final Component c, final Graphics g, final int x, final int y) {
            final Graphics2D g2 = (Graphics2D) g.create();
            try {
                g2.setRenderingHint(RenderingHints.KEY_ANTIALIASING, RenderingHints.VALUE_ANTIALIAS_ON);
                g2.setColor(ControlButtonIcon.inkFor(c));
                g2.setStroke(new BasicStroke(1.2f));
                final int spine_x = x + 2;
                g2.drawLine(spine_x, y + 1, spine_x, y + _size - 2); // the vertical "root" spine
                final int rows = 4;
                for (int i = 0; i < rows; i++) {
                    final int ty = y + 1 + Math.round((i * (_size - 3)) / (float) (rows - 1));
                    final double frac = _ascending ? (i / (double) (rows - 1)) : (1.0 - (i / (double) (rows - 1)));
                    final int len = 2 + (int) Math.round(frac * (_size - 5)); // branch length forms the ladder
                    g2.drawLine(spine_x, ty, spine_x + len, ty);
                }
            }
            finally {
                g2.dispose();
            }
        }
    }
}
