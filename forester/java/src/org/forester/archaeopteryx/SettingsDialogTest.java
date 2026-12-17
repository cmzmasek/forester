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

import java.awt.Component;
import java.awt.Container;
import java.awt.GraphicsEnvironment;
import java.util.ArrayList;
import java.util.List;

import javax.swing.JCheckBox;
import javax.swing.JComboBox;
import javax.swing.JFrame;
import javax.swing.JLabel;
import javax.swing.JList;
import javax.swing.JMenu;
import javax.swing.JMenuBar;
import javax.swing.JTabbedPane;
import javax.swing.ListCellRenderer;
import javax.swing.SwingUtilities;

import org.forester.phylogeny.Phylogeny;
import org.forester.phylogeny.PhylogenyNode;
import org.forester.phylogeny.data.NodeVisualData.NodeFill;
import org.forester.phylogeny.data.NodeVisualData.NodeShape;

/**
 * Integration test for {@link SettingsDialog}: builds the dialog over a real {@link MainFrame} and checks
 * that it has the expected tabs and that a bound checkbox drives its backing menu item (the {@code doClick}
 * binding that all the apply logic depends on). Also checks {@link SettingsDialog#prettyEnumName} (the
 * Node-shape/Node-fill display fix: "RECTANGLE" -> "Rectangle") purely, plus -- headful -- that those combos
 * actually render through it. The pure part runs everywhere; the GUI part is a no-op on a headless box.
 */
public final class SettingsDialogTest {

    /** The dialog is sized as often as a plain one that is packed and given a minimum: it measured its tab row by going
     *  up to 4000 px and back, and the window system now and then reported one of those sizes late (2026-12-16: 5 of 320
     *  openings were wrong for it). */
    private static boolean sizedOnce( final MainFrame mf ) throws Exception {
        final int plain = resizes( () -> {
            final javax.swing.JDialog d = new javax.swing.JDialog( SwingUtilities.getWindowAncestor( mf ), "plain" );
            final javax.swing.JPanel p = new javax.swing.JPanel();
            p.setPreferredSize( new java.awt.Dimension( 900, 700 ) );
            d.add( p );
            d.pack();
            d.setMinimumSize( new java.awt.Dimension( d.getWidth(), 300 ) );
            d.setLocationRelativeTo( mf );
            return d;
        } );
        final int settings = resizes( () -> new SettingsDialog( mf ) );
        if ( ( plain < 1 ) || ( settings > plain ) ) {
            System.out.println( "  [SettingsDialogTest] the dialog is resized " + settings + " times while it is built, a plain one "
                    + plain );
            return TestFail.here();
        }
        return true;
    }

    /** How often the window system or the program resizes the dialog while it is built and just after. */
    private static int resizes( final java.util.function.Supplier<javax.swing.JDialog> dialog ) throws Exception {
        final javax.swing.JDialog[] d = { null };
        final java.util.List<Object> resized = java.util.Collections.synchronizedList( new ArrayList<>() );
        final java.awt.event.AWTEventListener l = e -> {
            if ( e.getID() == java.awt.event.ComponentEvent.COMPONENT_RESIZED ) {
                resized.add( e.getSource() );
            }
        };
        java.awt.Toolkit.getDefaultToolkit().addAWTEventListener( l, java.awt.AWTEvent.COMPONENT_EVENT_MASK );
        try {
            SwingUtilities.invokeAndWait( () -> d[ 0 ] = dialog.get() );
            Thread.sleep( 300 );
            SwingUtilities.invokeAndWait( () -> d[ 0 ].dispose() );
        }
        finally {
            java.awt.Toolkit.getDefaultToolkit().removeAWTEventListener( l );
        }
        int n = 0;
        for( final Object o : resized.toArray() ) {
            n += ( o == d[ 0 ] ) ? 1 : 0;
        }
        return n;
    }

    public static boolean test() {
        if ( !prettyEnumNameOk() ) {
            return false;
        }
        if ( GraphicsEnvironment.isHeadless() ) {
            return true; // GUI integration test; nothing meaningful to do without a display toolkit
        }
        try {
            final Phylogeny phy = new Phylogeny();
            final PhylogenyNode root = new PhylogenyNode();
            root.addAsChild( new PhylogenyNode() );
            root.addAsChild( new PhylogenyNode() );
            phy.setRoot( root );
            phy.externalNodesHaveChanged();
            final Configuration conf = new Configuration();
            final MainFrame[] mf = new MainFrame[ 1 ];
            SwingUtilities.invokeAndWait( () -> mf[ 0 ] = MainFrameApplication
                    .createInstance( new Phylogeny[] { phy }, conf, "settings test" ) );
            final boolean[] ok = { true };
            ok[ 0 ] &= sizedOnce( mf[ 0 ] );
            SwingUtilities.invokeAndWait( () -> {
                // the menu bar must carry a "Settings" launcher and no longer the old "Options"/"Type" menus
                final JMenuBar bar = mf[ 0 ].getJMenuBar();
                boolean has_settings = false;
                boolean has_old = false;
                for ( int i = 0; i < bar.getMenuCount(); ++i ) {
                    final JMenu m = bar.getMenu( i );
                    if ( m == null ) {
                        continue;
                    }
                    if ( "Settings".equals( m.getText() ) ) {
                        has_settings = true;
                    }
                    if ( "Options".equals( m.getText() ) || "Type".equals( m.getText() ) ) {
                        has_old = true;
                    }
                }
                if ( !has_settings || has_old ) {
                    ok[ 0 ] = TestFail.here();
                }
                final SettingsDialog dlg = new SettingsDialog( mf[ 0 ] );
                if ( !dlg.tabsOnOneRowForTest() ) {
                    System.out.println( "  [SettingsDialogTest] the tab titles must fit on ONE row as opened" );
                    ok[ 0 ] = TestFail.here();
                }
                if ( !dlg.isMinimumSizeSet() || ( dlg.getMinimumSize().width < 900 ) ) { // or a drag wraps the tabs again
                    System.out.println( "  [SettingsDialogTest] the width it opens with is its minimum, got " + dlg.getMinimumSize() );
                    ok[ 0 ] = TestFail.here();
                }
                final java.awt.Rectangle usable = java.awt.GraphicsEnvironment.getLocalGraphicsEnvironment()
                        .getMaximumWindowBounds();
                if ( dlg.getWidth() > usable.width ) { // the one-row measurement must not leak its probe width
                    System.out.println( "  [SettingsDialogTest] dialog wider than the screen: " + dlg.getWidth() );
                    ok[ 0 ] = TestFail.here();
                }
                // ...and still at a UI font a good deal larger than the default (the user's display), which is
                // where a fixed default width wrapped the bar onto two rows once the ninth tab arrived
                final javax.swing.plaf.FontUIResource big = new javax.swing.plaf.FontUIResource(
                        javax.swing.UIManager.getFont( "TabbedPane.font" ).deriveFont( 19f ) );
                final Object old_font = javax.swing.UIManager.get( "TabbedPane.font" );
                javax.swing.UIManager.put( "TabbedPane.font", big );
                try {
                    final SettingsDialog large = new SettingsDialog( mf[ 0 ] );
                    if ( ( large.getWidth() < large.getMinimumSize().width ) || ( large.getMinimumSize().width >= usable.width ) ) {
                        // the dialog asks for the width one row needs; where that is the screen's width or more (a
                        // 1024x768 build machine at this font -- which also clamps the wide window the row is measured
                        // in) the window system refuses it, or it would leave the screen, and a wrap is all there is
                        System.out.println( "  [SettingsDialogTest] NOT CHECKED: one row at a large font needs a "
                                + large.getMinimumSize().width + " px dialog; this screen is " + usable.width
                                + " px wide and gives " + large.getWidth() );
                    }
                    else if ( !large.tabsOnOneRowForTest() ) {
                        System.out.println( "  [SettingsDialogTest] the tab titles must fit on one row at a large font too" );
                        ok[ 0 ] = TestFail.here();
                    }
                    large.dispose();
                }
                finally {
                    javax.swing.UIManager.put( "TabbedPane.font", old_font );
                }
                dlg.pack();
                final List<JTabbedPane> tabs = new ArrayList<>();
                collect( dlg.getContentPane(), JTabbedPane.class, tabs );
                // the former single "Display" tab was split into "Layout" / "Labels & Colors" / "Overlays", the
                // former "Search" tab (its one clumsy colorize-all-found setting) was removed entirely, an
                // "Application" tab (the launch-time update check) was added, and "File Reading" + "File Saving"
                // were fused into "Files" (the ninth tab wrapped the tab bar onto two rows) -> 8 tabs
                if ( tabs.isEmpty() || ( tabs.get( 0 ).getTabCount() != 8 ) ) {
                    ok[ 0 ] = TestFail.here();
                }
                else {
                    final List<String> titles = new ArrayList<>();
                    for ( int i = 0; i < tabs.get( 0 ).getTabCount(); ++i ) {
                        titles.add( tabs.get( 0 ).getTitleAt( i ) );
                    }
                    // the three split tabs are present, the retired combined "Display" and standalone "Search" tabs
                    // are gone, and the persistent-taxonomy-cache tab (with its on/off checkbox) is still there
                    if ( !titles.contains( "Layout" ) || !titles.contains( "Labels & Colors" )
                            || !titles.contains( "Overlays" ) || !titles.contains( "Application" )
                            || !titles.contains( "Files" ) || titles.contains( "File Reading" )
                            || titles.contains( "File Saving" ) || titles.contains( "Display" )
                            || titles.contains( "Search" ) || !titles.contains( "Taxonomy Cache" )
                            || ( findCheckBox( dlg.getContentPane(), "Use persistent cache" ) == null ) ) {
                        ok[ 0 ] = TestFail.here();
                    }
                }
                // the default width is widened so the whole tab-header row fits on ONE row (pack() alone sizes to
                // the narrow tab content and would wrap the header onto two cramped rows)
                if ( dlg.getWidth() < 900 ) {
                    ok[ 0 ] = TestFail.here();
                }
                // the retired "Behavior" section and its "Data returned on copy:" combo (the old "List Node
                // Data" config) must no longer appear anywhere in the dialog
                if ( ( findLabel( dlg.getContentPane(), "Behavior" ) != null )
                        || ( findLabel( dlg.getContentPane(), "Data returned on copy:" ) != null ) ) {
                    ok[ 0 ] = TestFail.here();
                }
                // the "Reset to Defaults" button must be present in the footer (its action is covered by
                // ResetToDefaultsTest; the modal confirm can't be clicked through here)
                boolean has_reset = false;
                final List<javax.swing.JButton> buttons = new ArrayList<>();
                collect( dlg.getContentPane(), javax.swing.JButton.class, buttons );
                for ( final javax.swing.JButton b : buttons ) {
                    if ( ( b.getText() != null ) && b.getText().startsWith( "Reset to Defaults" ) ) {
                        has_reset = true;
                    }
                }
                if ( !has_reset ) {
                    ok[ 0 ] = TestFail.here();
                }
                // a dialog checkbox must drive its backing menu item (the doClick binding)
                final boolean before = mf[ 0 ]._show_scale_cbmi.isSelected();
                final JCheckBox cb = findCheckBox( dlg.getContentPane(), mf[ 0 ]._show_scale_cbmi.getText() );
                if ( cb == null ) {
                    ok[ 0 ] = TestFail.here();
                }
                else {
                    cb.doClick();
                    if ( mf[ 0 ]._show_scale_cbmi.isSelected() == before ) {
                        ok[ 0 ] = TestFail.here(); // toggling the dialog control did not flip the menu item
                    }
                }
                // the Legend-column row must BE in the dialog (it is the only way to reach the setting) and, like
                // every other bound row, drive its backing menu item
                final JCheckBox legend_cb = findCheckBox( dlg.getContentPane(),
                                                          mf[ 0 ]._legend_column_cbmi.getText() );
                if ( legend_cb == null ) {
                    ok[ 0 ] = TestFail.here(); // no row: Settings cannot reach "Legend in Its Own Column" at all
                }
                else {
                    final boolean legend_before = mf[ 0 ]._legend_column_cbmi.isSelected();
                    if ( !legend_before ) {
                        ok[ 0 ] = TestFail.here(); // the row must come up TICKED: the setting is on by default
                    }
                    legend_cb.doClick();
                    if ( mf[ 0 ]._legend_column_cbmi.isSelected() == legend_before ) {
                        ok[ 0 ] = TestFail.here();
                    }
                    else if ( mf[ 0 ].getOptions().isReserveLegendColumn() ) {
                        ok[ 0 ] = TestFail.here(); // the click must reach Options, not just the menu item
                    }
                    legend_cb.doClick(); // put it back
                }
                // the Node-shape / Node-fill combos must render enum constants proper-cased, not ALL-CAPS: find
                // the actual combos in the dialog and confirm their installed renderer turns RECTANGLE/SOLID into
                // "Rectangle"/"Solid" (guards that the pretty renderer is really wired to these two combos)
                final List<JComboBox> combos = new ArrayList<>();
                collect( dlg.getContentPane(), JComboBox.class, combos );
                boolean saw_shape = false;
                boolean saw_fill = false;
                for ( final JComboBox<?> combo : combos ) {
                    if ( ( combo.getItemCount() > 0 ) && ( combo.getItemAt( 0 ) instanceof NodeShape ) ) {
                        saw_shape = true;
                        if ( !"Rectangle".equals( renderedText( combo, NodeShape.RECTANGLE ) ) ) {
                            ok[ 0 ] = TestFail.here();
                        }
                    }
                    else if ( ( combo.getItemCount() > 0 ) && ( combo.getItemAt( 0 ) instanceof NodeFill ) ) {
                        saw_fill = true;
                        if ( !"Solid".equals( renderedText( combo, NodeFill.SOLID ) ) ) {
                            ok[ 0 ] = TestFail.here();
                        }
                    }
                }
                if ( !saw_shape || !saw_fill ) {
                    ok[ 0 ] = TestFail.here(); // the combos we mean to check must actually be present
                }
                // The support-mode combo shows the threshold mode under the JS's name for it, "support dots"
                // (Christian, 2026-11-05), and the dot's size is a spinner of its own -- [1,30] px, opening at the
                // default 5 -- that reaches Options. The LITERALS are pinned here, not the constants they come from.
                boolean saw_support = false;
                for ( final JComboBox<?> combo : combos ) {
                    if ( ( combo.getItemCount() > 0 ) && ( combo.getItemAt( 0 ) instanceof Options.SUPPORT_VISUALIZATION ) ) {
                        saw_support = true;
                        final String shown = renderedText( combo, Options.SUPPORT_VISUALIZATION.THRESHOLD_MARKS );
                        if ( !"support dots".equals( shown ) ) {
                            System.out.println( "  [SettingsDialogTest] the threshold mode must show as \"support dots\", shows \""
                                    + shown + "\"" );
                            ok[ 0 ] = TestFail.here();
                        }
                    }
                }
                if ( !saw_support ) {
                    System.out.println( "  [SettingsDialogTest] no \"Show support as\" combo found" );
                    ok[ 0 ] = TestFail.here();
                }
                final javax.swing.JSpinner dot_size = spinnerAfter( dlg.getContentPane(), "Support dot size (px):" );
                if ( dot_size == null ) {
                    System.out.println( "  [SettingsDialogTest] no \"Support dot size (px):\" spinner found" );
                    ok[ 0 ] = TestFail.here();
                }
                else {
                    final javax.swing.SpinnerNumberModel m = (javax.swing.SpinnerNumberModel) dot_size.getModel();
                    if ( !Integer.valueOf( 1 ).equals( m.getMinimum() ) || !Integer.valueOf( 30 ).equals( m.getMaximum() )
                            || !Integer.valueOf( 5 ).equals( m.getValue() ) ) {
                        System.out.println( "  [SettingsDialogTest] the support dot size spinner must be [1,30] opening at 5, is ["
                                + m.getMinimum() + "," + m.getMaximum() + "] at " + m.getValue() );
                        ok[ 0 ] = TestFail.here();
                    }
                    dot_size.setValue( Integer.valueOf( 9 ) );
                    if ( mf[ 0 ].getOptions().getSupportDotSize() != 9 ) {
                        System.out.println( "  [SettingsDialogTest] the support dot size spinner must reach Options, which holds "
                                + mf[ 0 ].getOptions().getSupportDotSize() );
                        ok[ 0 ] = TestFail.here();
                    }
                    dot_size.setValue( Integer.valueOf( 5 ) ); // put it back
                }
                // A spinner's SEED is clamped into its range by the spinner helper itself (SpinnerNumberModel THROWS
                // on an out-of-range seed): an Options value no file could set today -- every saved preference is
                // clamped on load -- but one an embedding program or a later writer could. Opening Settings on it
                // must not throw, and the spinner shows the bound.
                final int kept_dot_size = mf[ 0 ].getOptions().getSupportDotSize();
                mf[ 0 ].getOptions().setSupportDotSize( 999 );
                try {
                    final SettingsDialog over = new SettingsDialog( mf[ 0 ] );
                    final javax.swing.JSpinner clamped = spinnerAfter( over.getContentPane(), "Support dot size (px):" );
                    if ( ( clamped == null ) || !Integer.valueOf( 30 ).equals( clamped.getValue() ) ) {
                        System.out.println( "  [SettingsDialogTest] an out-of-range support dot size (999) must open the spinner at its"
                                + " bound 30, opened at " + ( ( clamped == null ) ? "no spinner" : clamped.getValue() ) );
                        ok[ 0 ] = TestFail.here();
                    }
                    over.dispose();
                }
                catch ( final IllegalArgumentException e ) {
                    System.out.println( "  [SettingsDialogTest] Settings must open on an out-of-range support dot size: " + e );
                    ok[ 0 ] = TestFail.here();
                }
                finally {
                    mf[ 0 ].getOptions().setSupportDotSize( kept_dot_size );
                }
                dlg.dispose();
                mf[ 0 ].dispose();
            } );
            return ok[ 0 ];
        }
        catch ( final Throwable e ) {
            e.printStackTrace();
            return false;
        }
    }

    /** Pure check of {@link SettingsDialog#prettyEnumName}: single words are title-cased and underscores
     *  become spaces. Runs even when headless -- the display-string logic needs no toolkit. */
    private static boolean prettyEnumNameOk() {
        boolean ok = true;
        ok &= expectPretty( "Rectangle", SettingsDialog.prettyEnumName( NodeShape.RECTANGLE ) );
        ok &= expectPretty( "Circle", SettingsDialog.prettyEnumName( NodeShape.CIRCLE ) );
        ok &= expectPretty( "Default", SettingsDialog.prettyEnumName( NodeShape.DEFAULT ) );
        ok &= expectPretty( "None", SettingsDialog.prettyEnumName( NodeFill.NONE ) );
        ok &= expectPretty( "Solid", SettingsDialog.prettyEnumName( NodeFill.SOLID ) );
        // multi-word (underscore) constant: each word title-cased, underscore -> space
        ok &= expectPretty( "Lower Left",
                            SettingsDialog.prettyEnumName( Options.OVERVIEW_PLACEMENT_TYPE.LOWER_LEFT ) );
        return ok;
    }

    private static boolean expectPretty( final String expected, final String actual ) {
        if ( !expected.equals( actual ) ) {
            System.out.println( "  [SettingsDialogTest] prettyEnumName expected \"" + expected + "\", got \""
                    + actual + "\"" );
            return false;
        }
        return true;
    }

    /** The spinner on the same row as the label reading {@code text} (a {@code labeled(...)} row), or null. */
    private static javax.swing.JSpinner spinnerAfter( final Container c, final String text ) {
        final JLabel l = findLabel( c, text );
        if ( l == null ) {
            return null;
        }
        for ( final Component sib : l.getParent().getComponents() ) {
            if ( sib instanceof javax.swing.JSpinner ) {
                return (javax.swing.JSpinner) sib;
            }
        }
        return null;
    }

    /** The text the combo's installed renderer produces for {@code value} (how the item actually appears). */
    @SuppressWarnings( { "unchecked", "rawtypes" } )
    private static String renderedText( final JComboBox combo, final Object value ) {
        final ListCellRenderer r = combo.getRenderer();
        final Component c = r.getListCellRendererComponent( new JList(), value, -1, false, false );
        return ( c instanceof JLabel ) ? ( (JLabel) c ).getText() : null;
    }

    @SuppressWarnings( "unchecked" )
    private static <T> void collect( final Container c, final Class<T> type, final List<T> out ) {
        for ( final Component comp : c.getComponents() ) {
            if ( type.isInstance( comp ) ) {
                out.add( (T) comp );
            }
            if ( comp instanceof Container ) {
                collect( (Container) comp, type, out );
            }
        }
    }

    private static JCheckBox findCheckBox( final Container c, final String text ) {
        final List<JCheckBox> all = new ArrayList<>();
        collect( c, JCheckBox.class, all );
        for ( final JCheckBox cb : all ) {
            if ( text.equals( cb.getText() ) ) {
                return cb;
            }
        }
        return null;
    }

    private static JLabel findLabel( final Container c, final String text ) {
        final List<JLabel> all = new ArrayList<>();
        collect( c, JLabel.class, all );
        for ( final JLabel l : all ) {
            if ( text.equals( l.getText() ) ) {
                return l;
            }
        }
        return null;
    }

    public static void main( final String[] args ) {
        System.out.println( "SettingsDialog: " + ( test() ? "OK." : "FAILED." ) );
    }

    private SettingsDialogTest() {
    }
}
