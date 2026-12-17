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
import java.awt.Component;
import java.awt.Container;
import java.awt.Dimension;
import java.awt.LayoutManager;
import java.awt.Rectangle;
import java.awt.event.ComponentEvent;
import java.awt.event.ComponentListener;
import java.awt.event.MouseAdapter;
import java.awt.event.MouseEvent;
import java.util.ArrayList;
import java.util.List;
import java.util.Set;

import javax.swing.BorderFactory;
import javax.swing.JButton;
import javax.swing.JPanel;
import javax.swing.JScrollBar;
import javax.swing.JScrollPane;
import com.formdev.flatlaf.FlatClientProperties;
import javax.swing.JTabbedPane;
import javax.swing.JViewport;
import javax.swing.SwingConstants;
import javax.swing.event.ChangeEvent;
import javax.swing.event.ChangeListener;

import org.forester.phylogeny.Phylogeny;
import org.forester.util.ForesterUtil;

public class MainPanel extends JPanel implements ComponentListener {

    private static final long serialVersionUID = -2682765312661416435L;
    MainFrame _mainframe;
    List<TreePanel> _treepanels;
    ControlPanel _control_panel;
    private List<JScrollPane> _treegraphic_scroll_panes;
    private List<JPanel> _treegraphic_scroll_pane_panels;
    Configuration _configuration;
    private JTabbedPane _tabbed_pane;
    private TreeColorSet _colorset;
    private TreeFontSet _fontset;
    private Phylogeny _cut_or_copied_tree;
    private Set<Long> _copied_and_pasted_nodes;
    private TreePanel _clipboard_highlight_owner;
    private boolean _fit_owed;
    private JScrollPane _control_panel_scroller;
    private JPanel _show_control_panel_strip; // in the control panel's place while that is hidden
    private JButton _show_control_panel_b;
    private JPanel _west; // the control panel or its strip
    private boolean _tree_only;

    public MainPanel(final Configuration configuration, final MainFrame parent) {
        if (configuration == null) {
            throw new IllegalArgumentException("configuration is null");
        }
        addComponentListener(this);
        _configuration = configuration;
        _mainframe = parent;
        _treepanels = new ArrayList<TreePanel>();
        initialize();
        _control_panel = new ControlPanel(this, configuration);
        // Wrap the control panel so it scrolls vertically when the window is too short to show all
        // of its controls (it lays its rows out at their natural height rather than cramming them).
        _control_panel_scroller = new JScrollPane(_control_panel,
                JScrollPane.VERTICAL_SCROLLBAR_AS_NEEDED, JScrollPane.HORIZONTAL_SCROLLBAR_NEVER);
        // Keep the look-and-feel's own scroll-pane border (a thin line separating the control panel from
        // the tree canvas). Do NOT null it out: the L&F installs that border at construction, but a runtime
        // theme switch (updateComponentTreeUI) re-installs it -- so a null here made the border show up only
        // after the first theme toggle or tree load, leaving a fresh, tree-less startup looking "incomplete".
        _control_panel_scroller.getViewport().setBackground(_control_panel.getBackground());
        _control_panel_scroller.getVerticalScrollBar().setUnitIncrement(16);
        _show_control_panel_b = ControlPanel.panelArrow(ControlButtonIcon.Kind.SHOW_PANEL, "Show control panel");
        _show_control_panel_b.addActionListener(e -> setControlPanelShown(true));
        _show_control_panel_strip = new JPanel(new BorderLayout());
        _show_control_panel_strip.setBorder(BorderFactory.createEmptyBorder(
                _control_panel.hidePanelButtonTop(), 0, 0, 0)); // level with the arrow that hides the panel
        _show_control_panel_strip.add(_show_control_panel_b, BorderLayout.NORTH);
        _show_control_panel_strip.setVisible(false);
        // both stay in the window, one of them invisible, so a theme switch reaches both
        _west = new JPanel(new BorderLayout());
        _west.add(_show_control_panel_strip, BorderLayout.WEST);
        _west.add(_control_panel_scroller, BorderLayout.CENTER);
        add(_west, BorderLayout.WEST);
        setupTreeGraphic(configuration, getControlPanel());
        getControlPanel().showWhole();
    }

    MainPanel() {
    }

    public void addPhylogenyInNewTab(final Phylogeny phy,
                                     final Configuration config,
                                     final String default_name,
                                     final String full_path) {
        final TreePanel treepanel = new TreePanel(phy, config, this);
        // if this tree was saved after an annotation import, restore the remembered profile so File -> Re-import works
        // across a save/reload (the profile rides along as a property on the <phylogeny>)
        treepanel.setLastImportProfile(org.forester.archaeopteryx.tools.NodeDataImporter.readProfileFromTree(phy));
        // restore a saved per-tree Time-Axis config (aptx:time_axis on the <phylogeny>); a saved config wins over the
        // auto-derived default, and null (no/unparsable property) leaves this tab on auto-derive
        treepanel.applyTimeAxisConfig(TimeAxisConfig.readFromTree(phy));
        // ...and the saved FIGURE (aptx:figure on the <phylogeny>): the overlays, layout and which labels are drawn, so a
        // reopened tree looks like the figure that was saved rather than the defaults. Read here, but APPLIED at
        // the very end -- the phylogram/cladogram choice is stored per TAB INDEX, so it can only be set once this
        // tab exists and is the selected one. Applying it earlier wrote it onto whichever tab was in front.
        final FigureSpec figure = FigureSpec.readFrom(phy);
        getControlPanel().phylogenyAdded(config);
        treepanel.setControlPanel(getControlPanel());
        _treepanels.add(treepanel);
        final String name = tabTitleFor(phy, default_name, getTabbedPane().getTabCount() + 1);
        final JScrollPane treegraphic_scroll_pane = new JScrollPane(treepanel);
        // The overview, scale and tree name are painted at getVisibleRect-relative (viewport-fixed) positions.
        // With the default BLIT_SCROLL_MODE, dragging a scrollbar blits the existing pixels to a shifted
        // position (carrying those fixed items to the wrong place) and only repaints the newly-exposed strip,
        // so the stale overlay flickers for a frame before a full repaint corrects it -- the jitter seen only
        // when scrolling via the scrollbars. SIMPLE_SCROLL_MODE repaints the whole (node-culled) visible area on
        // every scroll instead, so the fixed items are always drawn at the right spot. No blit, no jitter.
        treegraphic_scroll_pane.getViewport().setScrollMode(JViewport.SIMPLE_SCROLL_MODE);
        // (No scrollbar AdjustmentListener repaints are needed: SIMPLE_SCROLL_MODE already repaints the whole
        // visible area on every scroll, which keeps the viewport-fixed overview/scale/name in step.)
        treegraphic_scroll_pane.getHorizontalScrollBar().setUnitIncrement(10);
        treegraphic_scroll_pane.getHorizontalScrollBar().setBlockIncrement(200);
        treegraphic_scroll_pane.getVerticalScrollBar().setUnitIncrement(10);
        treegraphic_scroll_pane.getVerticalScrollBar().setBlockIncrement(200);
        final JPanel treegraphic_scroll_pane_panel = new JPanel();
        treegraphic_scroll_pane_panel.setLayout(new BorderLayout());
        treegraphic_scroll_pane_panel.add(treegraphic_scroll_pane, BorderLayout.CENTER);
        // A dedicated horizontal scroller for the sequence-alignment window, under the tree canvas. Hidden unless the
        // alignment is wider than its window (managed by TreePanel.updateMsaScrollBar); pans only the MSA columns, so
        // the tree + labels stay put. Dragging it just changes the first shown column and repaints.
        final JScrollBar msa_scrollbar = new JScrollBar(JScrollBar.HORIZONTAL);
        msa_scrollbar.setVisible(false);
        msa_scrollbar.addAdjustmentListener(e -> {
            if (msa_scrollbar.getValue() != treepanel.getMsaColumnOffset()) {
                treepanel.setMsaColumnOffset(msa_scrollbar.getValue());
                treepanel.repaint();
            }
        });
        treegraphic_scroll_pane_panel.add(msa_scrollbar, BorderLayout.SOUTH);
        treepanel.setMsaScrollBar(msa_scrollbar);
        _treegraphic_scroll_pane_panels.add(treegraphic_scroll_pane_panel);
        _treegraphic_scroll_panes.add(treegraphic_scroll_pane);
        getTabbedPane().addTab(name, null, treegraphic_scroll_pane_panel, "");
        getTabbedPane().setSelectedIndex(getTabbedPane().getTabCount() - 1);
        if (figure != null) {
            // this tab is now the selected one, so the per-tab display type lands on it and not on its neighbour
            figure.applyTo(treepanel);
            // the shared checkboxes show the CURRENT tab, which this now is -- without this they would still show
            // the previous tab's toggles while the tree drew the restored figure's
            getControlPanel().reseedDisplayDataFromCurrentTab();
            // ...and so do the layout row and the zoom buttons
            getControlPanel().syncLayoutButtons();
            getControlPanel().updateZoomButtonsForLayout();
            if (getMainFrame() != null) {
                getMainFrame().refreshOpenSettingsDialog();
                getMainFrame().syncMatrixColumnOrderMenu(); // the figure may have set this tab to Manual
            }
        }
        getControlPanel().showWhole();
    }

    @Override
    public void componentHidden(final ComponentEvent e) {
        // Do nothing.
    }

    @Override
    public void componentMoved(final ComponentEvent e) {
        // Do nothing.
    }

    @Override
    public void componentResized(final ComponentEvent e) {
        fitIfOwed(); // the first layout resizes this panel, even when a host sized the viewer earlier
        if (getCurrentTreePanel() != null) {
            getCurrentTreePanel().updateOvSettings();
            getCurrentTreePanel().updateOvSizes();
        }
    }

    @Override
    public void componentShown(final ComponentEvent e) {
        // Do nothing.
    }

    public ControlPanel getControlPanel() {
        return _control_panel;
    }

    public Set<Long> getCopiedAndPastedNodes() {
        return _copied_and_pasted_nodes;
    }

    public TreePanel getCurrentTreePanel() {
        final int selected = getTabbedPane().getSelectedIndex();
        if (selected >= 0) {
            return _treepanels.get(selected);
        } else {
            if (_treepanels.size() == 1) {
                return _treepanels.get(0);
            } else {
                return null;
            }
        }
    }

    public Options getOptions() {
        return _mainframe.getOptions();
    }

    public JTabbedPane getTabbedPane() {
        return _tabbed_pane;
    }

    public TreeFontSet getTreeFontSet() {
        return _fontset;
    }

    public void setArrowCursor() {
        setCursor(TreePanel.ARROW_CURSOR);
        repaint();
    }

    public void setCopiedAndPastedNodes(final Set<Long> node_ids) {
        _copied_and_pasted_nodes = node_ids;
    }

    /** The tab whose tree holds the clipboard highlight's nodes (null when none): its edits fade the highlight. */
    TreePanel getClipboardHighlightOwner() {
        return _clipboard_highlight_owner;
    }

    void setClipboardHighlightOwner(final TreePanel owner) {
        _clipboard_highlight_owner = owner;
    }

    public void setWaitCursor() {
        setCursor(TreePanel.WAIT_CURSOR);
        repaint();
    }


    void adjustJScrollPane() {
        if (getTabbedPane() != null) {
            getCurrentScrollPanePanel().remove(getCurrentScrollPane());
            getCurrentScrollPanePanel().add(getCurrentScrollPane(), BorderLayout.CENTER);
        }
        getCurrentScrollPane().revalidate();
    }

    void closeCurrentPane() {
        final int index = getCurrentTabIndex();
        if ((index >= 0) && (getTabbedPane().getTabCount() > 0)) {
            // the tab's windows (node data, Tree Properties, Tree as Text) show a tree that is going away
            getTreePanels().get(index).removeAllEditNodeJFrames();
            // ...and so does the clock plot of it: closed now, since no paint of a tab may follow (the last tab)
            if ((getMainFrame() != null) && (getMainFrame().clockPlotWindow() != null)
                    && getMainFrame().clockPlotWindow().isFor(getTreePanels().get(index))) {
                getMainFrame().clockPlotWindow().dispose();
            }
            getTabbedPane().remove(index);
            getTreePanels().remove(index);
            _treegraphic_scroll_panes.remove(index);
            _treegraphic_scroll_pane_panels.remove(index);
            getControlPanel().phylogenyRemoved(index);
            if (getTreePanels().isEmpty() && (getMainFrame() != null)) {
                getMainFrame().fullScreen().leave(); // nothing left to see
            }
        }
    }

    Configuration getConfiguration() {
        return _configuration;
    }

    Phylogeny getCurrentPhylogeny() {
        if (getCurrentTreePanel() == null) {
            return null;
        }
        return getCurrentTreePanel().getPhylogeny();
    }

    JScrollPane getCurrentScrollPane() {
        if (_treegraphic_scroll_panes.size() > 0) {
            final int selected = getTabbedPane().getSelectedIndex();
            if (selected >= 0) {
                return _treegraphic_scroll_panes.get(selected);
            } else {
                return _treegraphic_scroll_panes.get(0);
            }
        } else {
            return null;
        }
    }

    JPanel getCurrentScrollPanePanel() {
        final int selected = getTabbedPane().getSelectedIndex();
        if (selected >= 0) {
            return _treegraphic_scroll_pane_panels.get(selected);
        } else {
            return _treegraphic_scroll_pane_panels.get(0);
        }
    }

    int getCurrentTabIndex() {
        final int selected = getTabbedPane().getSelectedIndex();
        if (selected >= 0) {
            return selected;
        } else {
            return 0;
        }
    }

    Phylogeny getCutOrCopiedTree() {
        return _cut_or_copied_tree;
    }



    MainFrame getMainFrame() {
        return _mainframe;
    }

    Phylogeny getPhylogeny(final int index) {
        if (getCurrentTreePanel() == null) {
            return null;
        }
        return _treepanels.get(index).getPhylogeny();
    }

    Dimension getSizeOfViewport() {
        return getCurrentScrollPane().getViewport().getExtentSize();
    }

    /**
     * True, and records a fit owed to {@link #fitIfOwed()}, while the viewport has no size: a fit at zero width would
     * shrink the labels.
     */
    boolean deferFitUntilSized() {
        if (getCurrentScrollPane() == null) {
            return false;
        }
        final Dimension viewport = getSizeOfViewport();
        if ((viewport.width > 0) && (viewport.height > 0)) {
            return false;
        }
        _fit_owed = true;
        return true;
    }

    /**
     * Runs the fit skipped for want of a size over every tab, showWholeAll then showWhole. Twice, each time from the
     * base font as {@link TreePanel#restoreLayoutAfterExport} does: scroll bars called for by the unfitted sizes
     * narrow the viewport the first pass measures.
     */
    private void fitIfOwed() {
        if (!_fit_owed || !isDisplayable() || deferFitUntilSized()) {
            return;
        }
        _fit_owed = false;
        for (int pass = 0; pass < 2; ++pass) {
            getTreeFontSet().setUserFontSize(getTreeFontSet().getUserFontSize());
            getControlPanel().showWholeAll();
            getControlPanel().showWhole();
            for (final JScrollPane scroll_pane : _treegraphic_scroll_panes) {
                scroll_pane.invalidate(); // a new preferred size does not invalidate the inactive tabs' panes
            }
            validate();
        }
    }

    /**
     * Shows or hides the control panel, for every tab of this window; a thin strip with an arrow stands in for a
     * hidden one. Its settings stay in force. A tree that was seen whole is fitted to its new room (a tab behind
     * the current one when it is next selected); one that was zoomed in keeps its zoom and its place. Not
     * remembered between sessions.
     */
    void setControlPanelShown(final boolean shown) {
        if (shown != isControlPanelShown()) {
            final List<TreePanel> whole = treesSeenWhole();
            _control_panel_scroller.setVisible(shown);
            _show_control_panel_strip.setVisible(!shown);
            validate();
            fitTrees(whole);
            if (getCurrentTreePanel() != null) {
                getCurrentTreePanel().requestFocusInWindow(); // not left on a button or field that is gone
            }
        }
        if (getMainFrame() != null) {
            getMainFrame().syncControlPanelItem();
        }
    }

    boolean isControlPanelShown() {
        return _control_panel_scroller.isVisible();
    }

    JButton showControlPanelButtonForTest() {
        return _show_control_panel_b;
    }

    /** True where the whole tree is in view: neither scroll bar has anywhere to go. */
    private static boolean isSeenWhole(final JScrollPane pane) {
        final Dimension tree = pane.getViewport().getViewSize();
        final Dimension room = pane.getViewport().getExtentSize();
        return (tree.width <= room.width) && (tree.height <= room.height);
    }

    private void fitCurrentTabIfOwed() {
        final TreePanel tp = getCurrentTreePanel();
        if ((tp != null) && tp.isFitOwed()) {
            getControlPanel().showWhole();
        }
    }

    /** The trees seen whole now, of all tabs: those to fit again when the window changes its size for full screen. */
    List<TreePanel> treesSeenWhole() {
        final List<TreePanel> whole = new ArrayList<>();
        for (int i = 0; i < _treepanels.size(); ++i) {
            if (isSeenWhole(_treegraphic_scroll_panes.get(i))) {
                whole.add(_treepanels.get(i));
            }
        }
        return whole;
    }

    /** Fits {@code trees} to the room they have now, one in a tab behind when that is next selected. */
    void fitTrees(final List<TreePanel> trees) {
        for (final TreePanel tp : trees) {
            tp.setFitOwed(true);
        }
        fitCurrentTabIfOwed();
    }

    /** Full screen: neither the control panel (nor its strip) nor the tabs, only the current tree. */
    void setTreeOnly(final boolean tree_only) {
        _tree_only = tree_only;
        _west.setVisible(!tree_only);
        _tabbed_pane.getParent().invalidate();
        validate();
    }

    /** Gives the tabbed pane all the room, or, when only the tree is to be seen, so much more that its tabs and
     *  its border lie outside it. */
    private final class TreesLayout implements LayoutManager {

        @Override
        public void layoutContainer(final Container parent) {
            final int w = parent.getWidth();
            final int h = parent.getHeight();
            _tabbed_pane.setBounds(0, 0, w, h);
            if (_tree_only && (_tabbed_pane.getSelectedComponent() != null)) {
                _tabbed_pane.doLayout();
                final Rectangle tree = _tabbed_pane.getSelectedComponent().getBounds();
                _tabbed_pane.setBounds(-tree.x, -tree.y, w + (w - tree.width), h + (h - tree.height));
            }
        }

        @Override
        public Dimension preferredLayoutSize(final Container parent) {
            return _tabbed_pane.getPreferredSize();
        }

        @Override
        public Dimension minimumLayoutSize(final Container parent) {
            return _tabbed_pane.getMinimumSize();
        }

        @Override
        public void addLayoutComponent(final String name, final Component c) {
        }

        @Override
        public void removeLayoutComponent(final Component c) {
        }
    }

    TreeColorSet getTreeColorSet() {
        return _colorset;
    }

    List<TreePanel> getTreePanels() {
        return _treepanels;
    }

    void initialize() {
        setTreeFontSet(new TreeFontSet(this));
        getTreeFontSet().setBaseFont(getOptions().getBaseFont());
        setLayout(new BorderLayout());
        setTreeColorSet(TreeColorSet.createInstance(getConfiguration()));
        _treegraphic_scroll_panes = new ArrayList<JScrollPane>();
        _treegraphic_scroll_pane_panels = new ArrayList<JPanel>();
        _tabbed_pane = new JTabbedPane(SwingConstants.TOP);
        // An "x" on every tab. The closing itself is the SAME path as File > Close Tab and the tab right-click
        // menu -- MainFrameApplication.closeTabAt, which selects the tab first and then runs closeCurrentPane, so
        // the unsaved-changes confirmation and the per-tab teardown happen exactly once, in one place. FlatLaf
        // draws and hit-tests the button itself (a Swing JTabbedPane has no close button of its own), and the
        // callback hands back the tab's COMPONENT rather than an index -- deliberately, since an index captured
        // when the button was drawn would be stale the moment another tab closed.
        _tabbed_pane.putClientProperty(FlatClientProperties.TABBED_PANE_TAB_CLOSABLE, Boolean.TRUE);
        _tabbed_pane.putClientProperty(FlatClientProperties.TABBED_PANE_TAB_CLOSE_TOOLTIPTEXT, "Close this tree");
        _tabbed_pane.putClientProperty(FlatClientProperties.TABBED_PANE_TAB_CLOSE_CALLBACK,
                (java.util.function.BiConsumer<JTabbedPane, Integer>) (pane, index) -> {
                    if ((_mainframe instanceof MainFrameApplication) && (index != null)) {
                        ((MainFrameApplication) _mainframe).closeTabAt(index.intValue());
                    }
                });
        _tabbed_pane.addChangeListener(new ChangeListener() {

            // This method is called whenever the selected tab changes
            @Override
            public void stateChanged(final ChangeEvent evt) {
                getControlPanel().tabChanged();
                fitCurrentTabIfOwed();
            }
        });
        // A tab's title IS the tree name (save writes it back onto the tree). Double-clicking a tab opens the
        // Tree Properties window (name, description, metadata, statistics); the tab right-click menu offers the
        // same item (see MainFrameApplication.createTabPopupMenu).
        _tabbed_pane.addMouseListener(new MouseAdapter() {

            @Override
            public void mouseClicked(final MouseEvent e) {
                if ((e.getClickCount() == 2) && (e.getButton() == MouseEvent.BUTTON1)) {
                    final int i = _tabbed_pane.indexAtLocation(e.getX(), e.getY());
                    if ((i >= 0) && (_mainframe != null)) {
                        _tabbed_pane.setSelectedIndex(i);
                        _mainframe.showTreeProperties();
                    }
                }
            }
        });
        _tabbed_pane.setTabLayoutPolicy(JTabbedPane.SCROLL_TAB_LAYOUT);
        final JPanel trees = new JPanel(new TreesLayout());
        trees.add(_tabbed_pane);
        add(trees, BorderLayout.CENTER);
    }

    void setCutOrCopiedTree(final Phylogeny cut_or_copied_tree) {
        _cut_or_copied_tree = cut_or_copied_tree;
    }


    void setTitleOfSelectedTab(final String title) {
        final int selected = getTabbedPane().getSelectedIndex();
        if (selected >= 0) {
            getTabbedPane().setTitleAt(selected, title);
        }
    }

    /**
     * Re-derives the tab label of {@code tp}'s tab from its tree ({@link #tabTitleFor}: name, else identifier, else
     * the file's base name, else "[n]"). Used after a rename in the Tree Properties window -- which may belong to
     * a tab that is not the selected one -- and after an undo/redo restore.
     */
    void syncTabTitle(final TreePanel tp) {
        final int i = _treepanels.indexOf(tp);
        if ((i < 0) || (i >= getTabbedPane().getTabCount()) || (tp.getPhylogeny() == null)) {
            return;
        }
        final String fallback = (tp.getTreeFile() != null) ? tp.getTreeFile().getName() : null;
        getTabbedPane().setTitleAt(i, tabTitleFor(tp.getPhylogeny(), fallback, i + 1));
    }

    /**
     * The label a tab carries for {@code phy}: its name, else its identifier, else {@code fallback} (e.g. the
     * loaded file's base name), else a positional "[n]" placeholder. Shared by tab creation and by the
     * undo/redo tab-title re-sync, so an unnamed tree always gets a stable, never-empty label -- never a stale
     * one left over from a since-undone rename.
     */
    static String tabTitleFor(final Phylogeny phy, final String fallback, final int positional) {
        if (!ForesterUtil.isEmpty(phy.getName())) {
            return phy.getName();
        }
        if (phy.getIdentifier() != null) {
            return phy.getIdentifier().toString();
        }
        if (!ForesterUtil.isEmpty(fallback)) {
            return fallback;
        }
        return "[" + positional + "]";
    }

    void setTreeColorSet(final TreeColorSet colorset) {
        _colorset = colorset;
        for (final TreePanel p : getTreePanels()) {
            p.setBackground(colorset.getBackgroundColor());
        }
    }

    void setTreeFontSet(final TreeFontSet fontset) {
        _fontset = fontset;
    }

    void setupTreeGraphic(final Configuration config_settings, final ControlPanel control) {
        control.setSpeciesColors(config_settings.getSpeciesColors());
    }

    void terminate() {
        for (final TreePanel atvtreepanel : _treepanels) {
            atvtreepanel.removeAllEditNodeJFrames();
        }
    }

}
