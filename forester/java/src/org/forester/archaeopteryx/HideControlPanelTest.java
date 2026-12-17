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
import java.awt.Dimension;
import java.awt.GraphicsEnvironment;
import java.awt.Graphics2D;
import java.awt.Point;
import java.awt.Toolkit;
import java.awt.event.KeyEvent;
import java.awt.image.BufferedImage;
import java.util.Arrays;

import javax.swing.JButton;
import javax.swing.JLabel;
import javax.swing.JScrollPane;
import javax.swing.JViewport;
import javax.swing.KeyStroke;
import javax.swing.SwingUtilities;
import javax.swing.UIManager;

import org.forester.phylogeny.Phylogeny;
import org.forester.phylogeny.PhylogenyNode;

/**
 * Hiding the control panel ({@link MainPanel#setControlPanelShown}), driven through its own two arrows, the View
 * menu and Reset to Defaults: in each of the five layouts the tree gets the room and is fitted to it, and showing
 * the panel again brings back the same picture; a tree zoomed in keeps its zoom and its place; a tab behind the
 * current one is treated the same when it comes to the front; the arrow back stands where the arrow away was and
 * follows the theme; a fixed-size export does not change.
 */
public final class HideControlPanelTest {

    private static final int WIDTH  = 900;
    private static final int HEIGHT = 680;
    private static boolean   _ok;

    public static void main( final String[] args ) {
        final boolean ok = test();
        System.out.println( "HideControlPanel: " + ( ok ? "OK." : "FAILED." ) );
        System.exit( ok ? 0 : 1 );
    }

    public static boolean test() {
        if ( GraphicsEnvironment.isHeadless() ) {
            return true; // needs a window
        }
        _ok = true;
        try {
            inWindow( HideControlPanelTest::everyLayoutGetsTheRoom, tree( 12 ) );
            inWindow( HideControlPanelTest::panelKeepsItsWidth, tree( 12 ) );
            inWindow( HideControlPanelTest::zoomedInStaysPut, tree( 12 ) );
            inWindow( HideControlPanelTest::tabsBehind, tree( 12 ), tree( 30 ) );
            inWindow( HideControlPanelTest::menuAndReset, tree( 12 ) );
            inWindow( HideControlPanelTest::arrowsAndTheme, tree( 12 ) );
            inWindow( HideControlPanelTest::exportUnchanged, tree( 12 ) );
            inWindow( HideControlPanelTest::noTree );
            embedded();
        }
        catch ( final Throwable e ) {
            e.printStackTrace();
            return false;
        }
        return _ok;
    }

    private interface Check {

        void run( MainFrame mf ) throws Exception;
    }

    private static void inWindow( final Check check, final Phylogeny... trees ) throws Exception {
        final MainFrame[] mf = { null };
        SwingUtilities.invokeAndWait(
                () -> mf[ 0 ] = MainFrameApplication.createInstance( trees, new Configuration(), "hide panel" ) );
        try {
            TestWindows.settle( mf[ 0 ]._window, WIDTH, HEIGHT );
            onEventThread( () -> check.run( mf[ 0 ] ) );
        }
        finally {
            SwingUtilities.invokeAndWait( () -> mf[ 0 ].dispose() );
        }
    }

    private interface Step {

        void run() throws Exception;
    }

    private static void onEventThread( final Step step ) throws Exception {
        final Throwable[] thrown = { null };
        SwingUtilities.invokeAndWait( () -> {
            try {
                step.run();
            }
            catch ( final Throwable e ) {
                thrown[ 0 ] = e;
            }
        } );
        if ( thrown[ 0 ] != null ) {
            throw new Exception( thrown[ 0 ] );
        }
    }

    private static void everyLayoutGetsTheRoom( final MainFrame mf ) {
        final MainPanel mp = mf.getMainPanel();
        final ControlPanel cp = mp.getControlPanel();
        for( final LayoutIcon.Kind kind : LayoutIcon.Kind.values() ) {
            cp.getLayoutButton( kind ).doClick();
            mf.showWhole();
            final Dimension room = mp.getSizeOfViewport();
            final BufferedImage before = picture( mp );
            final Dimension tree = mp.getCurrentTreePanel().getPreferredSize();
            final int panel_width = panelScroller( mp ).getWidth();
            cp.hidePanelButtonForTest().doClick();
            check( !mp.isControlPanelShown() && mp.showControlPanelButtonForTest().isShowing(),
                   kind + ": hidden, with the arrow back in its place" );
            final int strip_width = mp.showControlPanelButtonForTest().getParent().getWidth();
            check( ( strip_width > 0 ) && ( strip_width < ( panel_width / 4 ) ),
                   kind + ": the strip is thin: " + strip_width + " of the panel's " + panel_width );
            final Dimension wide = mp.getSizeOfViewport();
            check( ( wide.width == ( ( room.width + panel_width ) - strip_width ) ) && ( wide.height == room.height ),
                   kind + ": the tree gets the panel's room: " + room + " -> " + wide );
            final Dimension fitted = mp.getCurrentTreePanel().getPreferredSize();
            check( fitted.width <= wide.width && fitted.height <= wide.height, kind + ": and is whole in it" );
            check( ( tree.width <= room.width ) && ( fitted.width > ( tree.width + ( ( panel_width - strip_width ) / 2 ) ) ),
                   kind + ": fitted to it: " + tree + " -> " + fitted + " in " + wide );
            mp.showControlPanelButtonForTest().doClick();
            check( mp.isControlPanelShown() && !mp.showControlPanelButtonForTest().isShowing(),
                   kind + ": and back" );
            check( mp.getSizeOfViewport().equals( room ), kind + ": the room is as it was: " + room + " -> "
                    + mp.getSizeOfViewport() );
            check( same( before, picture( mp ) ), kind + ": the same picture again" );
        }
    }

    /** The panel's width must not follow a label whose words change as the tree is fitted ("(no effect)" beside the
     *  tree share): on Linux that label is the widest row, and the tree was fitted beside a panel that then grew. */
    private static void panelKeepsItsWidth( final MainFrame mf ) {
        final JLabel share = mf.getMainPanel().getControlPanel().treeShareLabelForTest();
        share.setText( "Tree share: 40%" );
        final int without = share.getPreferredSize().width;
        share.setText( "Tree share: 40% (no effect)" );
        check( Math.abs( without - share.getPreferredSize().width ) <= 1, "the tree share's label keeps its width: "
                + without + " / " + share.getPreferredSize().width );
    }

    private static void zoomedInStaysPut( final MainFrame mf ) {
        final MainPanel mp = mf.getMainPanel();
        final ControlPanel cp = mp.getControlPanel();
        for( final LayoutIcon.Kind kind : LayoutIcon.Kind.values() ) {
            cp.getLayoutButton( kind ).doClick();
            mf.showWhole();
            for( int i = 0; i < 12; ++i ) {
                cp.zoomInX( 1.2f, 1.2f );
                if ( !mp.getCurrentTreePanel().isRadialLayout() ) {
                    cp.zoomInY( 1.2f );
                }
            }
            cp.displayedViewChanged();
            mp.validate();
            final JViewport view = mp.getCurrentScrollPane().getViewport();
            final Dimension tree = view.getViewSize();
            check( ( tree.width > ( view.getExtentSize().width * 2 ) )
                    && ( tree.height > ( view.getExtentSize().height * 2 ) ), kind + ": zoomed well in: " + tree );
            final Point place = new Point( 200, 170 );
            view.setViewPosition( place );
            final float x = mp.getCurrentTreePanel().getXdistance();
            final float y = mp.getCurrentTreePanel().getYdistance();
            for( final boolean shown : new boolean[] { false, true } ) {
                mp.setControlPanelShown( shown );
                check( ( mp.getCurrentTreePanel().getXdistance() == x ) && ( mp.getCurrentTreePanel().getYdistance() == y )
                        && mp.getCurrentTreePanel().getPreferredSize().equals( tree ), kind + ": the zoom stays, panel shown " + shown );
                check( view.getViewPosition().equals( place ),
                       kind + ": the place stays, panel shown " + shown + ": " + view.getViewPosition() );
            }
        }
    }

    private static void tabsBehind( final MainFrame mf ) {
        final MainPanel mp = mf.getMainPanel();
        final ControlPanel cp = mp.getControlPanel();
        mp.getTabbedPane().setSelectedIndex( 0 );
        mf.showWhole();
        final TreePanel whole = mp.getCurrentTreePanel();
        mp.getTabbedPane().setSelectedIndex( 1 );
        mf.showWhole();
        mp.validate();
        final TreePanel zoomed = mp.getCurrentTreePanel();
        check( whole != zoomed, "two tabs" );
        cp.hidePanelButtonForTest().doClick();
        for( int i = 0; i < 12; ++i ) {
            cp.zoomInY( 1.2f );
        }
        cp.displayedViewChanged();
        mp.validate();
        final int before = whole.getPreferredSize().width;
        mp.getTabbedPane().setSelectedIndex( 0 );
        check( whole.getPreferredSize().width > ( before + 50 ), "the tab behind is fitted when it comes forward: "
                + before + " -> " + whole.getPreferredSize().width );
        mp.showControlPanelButtonForTest().doClick();
        final float y = zoomed.getYdistance();
        mp.getTabbedPane().setSelectedIndex( 1 );
        check( zoomed.getYdistance() == y, "a zoomed tab behind keeps its zoom" );
        // zoomed by its owner after the panel went: not fitted over their heads the next time it comes forward
        mp.getTabbedPane().setSelectedIndex( 0 );
        for( int i = 0; i < 12; ++i ) {
            cp.zoomInY( 1.2f );
        }
        cp.displayedViewChanged();
        final float own = whole.getYdistance();
        mp.getTabbedPane().setSelectedIndex( 1 );
        mp.getTabbedPane().setSelectedIndex( 0 );
        check( whole.getYdistance() == own, "a fit is owed once" );
    }

    private static void menuAndReset( final MainFrame mf ) {
        final MainPanel mp = mf.getMainPanel();
        check( KeyStroke.getKeyStroke( KeyEvent.VK_B, Toolkit.getDefaultToolkit().getMenuShortcutKeyMaskEx() )
                .equals( mf._control_panel_item.getAccelerator() ), "the shortcut" );
        check( "Hide Control Panel".equals( mf._control_panel_item.getText() ), "the entry offers to hide it" );
        mf._control_panel_item.doClick();
        check( !mp.isControlPanelShown(), "the entry hides it" );
        check( "Show Control Panel".equals( mf._control_panel_item.getText() ), "the entry offers to show it" );
        mf._control_panel_item.doClick();
        check( mp.isControlPanelShown() && "Hide Control Panel".equals( mf._control_panel_item.getText() ),
               "the entry shows it" );
        mp.getControlPanel().hidePanelButtonForTest().doClick();
        check( "Show Control Panel".equals( mf._control_panel_item.getText() ), "the entry follows the arrow" );
        mf.resetToDefaults();
        check( mp.isControlPanelShown() && "Hide Control Panel".equals( mf._control_panel_item.getText() ),
               "Reset to Defaults shows it" );
    }

    private static void arrowsAndTheme( final MainFrame mf ) {
        final MainPanel mp = mf.getMainPanel();
        final JButton away = mp.getControlPanel().hidePanelButtonForTest();
        final Point at = SwingUtilities.convertPoint( away, away.getWidth() / 2, away.getHeight() / 2, mp );
        check( away.getToolTipText().startsWith( "Hide control panel: " ), "the arrow says what it does" );
        away.doClick();
        final JButton back = mp.showControlPanelButtonForTest();
        final Point there = SwingUtilities.convertPoint( mp, at, back );
        check( back.contains( there ), "a second click at the same place undoes the first: " + there );
        check( "Show control panel".equals( back.getToolTipText() ), "the arrow back says what it does" );
        check( !ControlPanelCheatSheet.entries( mp.getControlPanel() ).isEmpty(), "the cheat sheet still has the panel" );
        final int light = back.getParent().getBackground().getRGB();
        mf.setDarkMode( true );
        check( ( back.getParent().getBackground().getRGB() != light ) && ( back.getParent().getBackground()
                .getRGB() == UIManager.getColor( "Panel.background" ).getRGB() ), "the strip follows the theme" );
        check( !mp.isControlPanelShown() && back.isShowing(), "a theme switch leaves the panel hidden" );
        back.doClick();
        check( mp.getControlPanel().getBackground().getRGB() == UIManager.getColor( "Panel.background" ).getRGB(),
               "so does the panel that was hidden through it" );
        mf.setDarkMode( false );
    }

    private static void exportUnchanged( final MainFrame mf ) throws Exception {
        final MainPanel mp = mf.getMainPanel();
        final byte[] shown = export( mp );
        mp.setControlPanelShown( false );
        check( Arrays.equals( shown, export( mp ) ), "a fixed-size export does not change" );
    }

    private static byte[] export( final MainPanel mp ) throws Exception {
        final java.io.File f = java.io.File.createTempFile( "hide-panel", ".png" );
        try {
            AptxUtil.writePhylogenyToGraphicsFileAtSize( f.toString(), mp.getCurrentTreePanel(),
                                                         AptxUtil.GraphicsExportType.PNG, mp.getOptions(),
                                                         new ExportSizeSpec( ExportSizeSpec.Unit.MILLIMETERS, 120, 100, 72 ) );
            return java.nio.file.Files.readAllBytes( f.toPath() );
        }
        finally {
            f.delete();
        }
    }

    private static void noTree( final MainFrame mf ) {
        mf._control_panel_item.doClick();
        check( !mf.getMainPanel().isControlPanelShown(), "hidden with no tree open" );
        mf._control_panel_item.doClick();
        check( mf.getMainPanel().isControlPanelShown(), "and shown" );
    }

    private static void embedded() throws Exception {
        onEventThread( () -> {
            final MainFrame viewer = MainFrameApplication.createEmbeddedInstance( new Phylogeny[] { tree( 12 ) },
                                                                                  new Configuration(), "embedded" );
            final MainPanel mp = viewer.getMainPanel();
            mp.getControlPanel().hidePanelButtonForTest().doClick();
            check( !mp.isControlPanelShown(), "an embedded viewer's panel hides too" );
            mp.showControlPanelButtonForTest().doClick();
            check( mp.isControlPanelShown(), "and comes back" );
            check( mp.getControlPanel().getThemeToggleButton() == null, "with no theme switch beside the arrow" );
            viewer.dispose();
        } );
    }

    private static Container panelScroller( final MainPanel mp ) {
        return SwingUtilities.getAncestorOfClass( JScrollPane.class, mp.getControlPanel() );
    }

    private static BufferedImage picture( final MainPanel mp ) {
        final Component c = mp.getCurrentScrollPane();
        final BufferedImage i = new BufferedImage( c.getWidth(), c.getHeight(), BufferedImage.TYPE_INT_RGB );
        final Graphics2D g = i.createGraphics();
        c.printAll( g );
        g.dispose();
        return i;
    }

    private static boolean same( final BufferedImage a, final BufferedImage b ) {
        return ( a.getWidth() == b.getWidth() ) && ( a.getHeight() == b.getHeight() )
                && Arrays.equals( a.getRGB( 0, 0, a.getWidth(), a.getHeight(), null, 0, a.getWidth() ),
                                  b.getRGB( 0, 0, b.getWidth(), b.getHeight(), null, 0, b.getWidth() ) );
    }

    /** A ladder of {@code tips} tips on branches of unlike lengths. */
    private static Phylogeny tree( final int tips ) {
        PhylogenyNode below = null;
        for( int i = 0; i < tips; ++i ) {
            final PhylogenyNode tip = new PhylogenyNode();
            tip.setName( "Tip number " + i );
            tip.setDistanceToParent( 0.1 + ( ( i % 4 ) * 0.13 ) );
            if ( below == null ) {
                below = tip;
                continue;
            }
            final PhylogenyNode both = new PhylogenyNode();
            both.setDistanceToParent( 0.07 + ( ( i % 3 ) * 0.05 ) );
            both.addAsChild( below );
            both.addAsChild( tip );
            below = both;
        }
        final Phylogeny phy = new Phylogeny();
        phy.setRoot( below );
        phy.setRooted( true );
        phy.setName( "ladder " + tips );
        phy.recalculateNumberOfExternalDescendants( true );
        return phy;
    }

    private static void check( final boolean right, final String what ) {
        if ( !right ) {
            System.out.println( "  HideControlPanelTest: " + what );
            _ok = false;
        }
    }
}
