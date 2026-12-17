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
import java.awt.Dimension;
import java.awt.Graphics2D;
import java.awt.GraphicsEnvironment;
import java.awt.Point;
import java.awt.Rectangle;
import java.awt.event.InputEvent;
import java.awt.event.KeyEvent;
import java.awt.event.KeyListener;
import java.awt.image.BufferedImage;
import java.util.Arrays;

import javax.swing.JDialog;
import javax.swing.JFrame;
import javax.swing.JViewport;
import javax.swing.KeyStroke;
import javax.swing.SwingUtilities;

import org.forester.phylogeny.Phylogeny;
import org.forester.phylogeny.PhylogenyNode;
import org.forester.util.ForesterUtil;

/**
 * Full screen ({@link FullScreen}), on a stand-in for the screen that only makes the window larger, so that a test
 * run does not take the display over: only the tree is left, fitted to its room in each of the five layouts; Esc
 * leaves and everything is as it was; the menu shortcuts go on working; open dialogs are put away and come back;
 * a window that could not stand in front leaves full screen first. Where the platform needs no more than Java
 * itself (Windows, Linux) the real screen is taken once too.
 */
public final class FullScreenTest {

    private static final int WIDTH  = 760;
    private static final int HEIGHT = 560;
    private static boolean   _ok;

    public static void main( final String[] args ) {
        final boolean ok = test();
        System.out.println( "FullScreen: " + ( ok ? "OK." : "FAILED." ) );
        System.exit( ok ? 0 : 1 );
    }

    public static boolean test() {
        if ( GraphicsEnvironment.isHeadless() ) {
            return true; // needs a window
        }
        _ok = true;
        try {
            inWindow( FullScreenTest::everyLayout, tree( 12 ) );
            inWindow( FullScreenTest::zoomedIn, tree( 12 ) );
            inWindow( FullScreenTest::keysAndMenu, tree( 12 ) );
            inWindow( FullScreenTest::hiddenPanelStaysHidden, tree( 12 ) );
            inWindow( FullScreenTest::dialogs, tree( 12 ) );
            inWindow( FullScreenTest::windowsOfTheirOwn, tree( 12 ) );
            inWindow( FullScreenTest::lastTabClosed, tree( 12 ) );
            inWindow( FullScreenTest::noTree );
            inWindow( FullScreenTest::closedInFullScreen, tree( 12 ) );
            embedded();
            if ( ForesterUtil.isMac() ) {
                System.out.print( "(the real screen: NOT CHECKED on a Mac) " );
            }
            else {
                inWindow( FullScreenTest::theRealScreen, tree( 12 ) );
            }
        }
        catch ( final Throwable e ) {
            e.printStackTrace();
            return false;
        }
        return _ok;
    }

    /** Makes the window larger, and says it is out of full screen only when told. */
    private static final class StandIn implements FullScreen.Screen {

        private Rectangle _before;
        private int       _entered;
        private int       _left;
        private boolean   _slow;

        @Override
        public String refusal() {
            return null;
        }

        @Override
        public void enter( final JFrame window ) {
            ++_entered;
            _before = window.getBounds();
            window.setSize( WIDTH + 130, HEIGHT + 110 );
        }

        @Override
        public void leave( final JFrame window ) {
            ++_left;
            window.setBounds( _before );
        }

        @Override
        public boolean isOver( final JFrame window ) {
            return !_slow;
        }
    }

    private static void everyLayout( final MainFrame mf, final StandIn screen ) throws Exception {
        final MainPanel mp = mf.getMainPanel();
        for( final LayoutIcon.Kind kind : LayoutIcon.Kind.values() ) {
            final BufferedImage[] before = { null };
            final Dimension[] room = { null };
            onEventThread( () -> {
                mp.getControlPanel().getLayoutButton( kind ).doClick();
                mf.showWhole();
                before[ 0 ] = picture( mp );
                room[ 0 ] = mp.getSizeOfViewport();
                mf._full_screen_item.doClick();
            } );
            settle( mf );
            onEventThread( () -> {
                check( mf.fullScreen().isOn() && !mp.getControlPanel().isShowing()
                        && !mp.showControlPanelButtonForTest().isShowing(), kind + ": no control panel, no strip" );
                check( mf._jmenubar.getHeight() == 0, kind + ": no menu bar" );
                final Dimension all = mf._window.getContentPane().getSize();
                final Dimension view = mp.getSizeOfViewport();
                check( ( all.width - view.width <= 2 ) && ( all.height - view.height <= 2 ),
                       kind + ": the tree has all the room: " + view + " of " + all );
                final Point at = SwingUtilities.convertPoint( mp.getCurrentScrollPane(), 0, 0, mf._window.getContentPane() );
                check( at.equals( new Point( 0, 0 ) ), kind + ": from the corner on: " + at );
                final Dimension tree = mp.getCurrentTreePanel().getPreferredSize();
                check( ( tree.width <= view.width ) && ( tree.height <= view.height )
                        && ( tree.width > ( room[ 0 ].width + 100 ) ) && ( tree.height > ( room[ 0 ].height + 60 ) ),
                       kind + ": the tree is fitted to it: " + tree + " in " + view + ", before in " + room[ 0 ] );
                press( mp, KeyEvent.VK_ESCAPE );
            } );
            settle( mf );
            onEventThread( () -> {
                check( !mf.fullScreen().isOn() && mp.isControlPanelShown() && mp.getControlPanel().isShowing()
                        && ( mf._jmenubar.getHeight() > 0 ), kind + ": Esc leaves, all is back" );
                check( mp.getSizeOfViewport().equals( room[ 0 ] ), kind + ": the room is as it was" );
                check( same( before[ 0 ], picture( mp ) ), kind + ": the same picture again" );
            } );
        }
        check( ( screen._entered == 5 ) && ( screen._left == 5 ), "in and out once each" );
    }

    private static void zoomedIn( final MainFrame mf, final StandIn screen ) throws Exception {
        final MainPanel mp = mf.getMainPanel();
        for( final LayoutIcon.Kind kind : LayoutIcon.Kind.values() ) {
            final Dimension[] tree = { null };
            final Point place = new Point( 200, 170 );
            onEventThread( () -> {
                mp.getControlPanel().getLayoutButton( kind ).doClick();
                mf.showWhole();
                for( int i = 0; i < 12; ++i ) {
                    mp.getControlPanel().zoomInX( 1.2f, 1.2f );
                    if ( !mp.getCurrentTreePanel().isRadialLayout() ) {
                        mp.getControlPanel().zoomInY( 1.2f );
                    }
                }
                mp.getControlPanel().displayedViewChanged();
                mp.validate();
                final JViewport view = mp.getCurrentScrollPane().getViewport();
                view.setViewPosition( place );
                tree[ 0 ] = view.getViewSize();
            } );
            for( int i = 0; i < 2; ++i ) {
                final String when = kind + ( i == 0 ? ", in full screen: " : ", after it: " );
                onEventThread( () -> mf.fullScreen().toggle() );
                settle( mf );
                onEventThread( () -> {
                    final JViewport view = mp.getCurrentScrollPane().getViewport();
                    check( view.getViewSize().equals( tree[ 0 ] ), when + "the zoom stays: " + tree[ 0 ] + " -> " + view.getViewSize() );
                    check( view.getViewPosition().equals( place ), when + "the place stays: " + view.getViewPosition() );
                } );
            }
        }
    }

    private static void keysAndMenu( final MainFrame mf, final StandIn screen ) throws Exception {
        final MainPanel mp = mf.getMainPanel();
        onEventThread( () -> {
            final KeyStroke expected = ForesterUtil.isMac()
                    ? KeyStroke.getKeyStroke( KeyEvent.VK_F, InputEvent.CTRL_DOWN_MASK | InputEvent.META_DOWN_MASK )
                    : KeyStroke.getKeyStroke( KeyEvent.VK_F11, 0 );
            check( expected.equals( mf._full_screen_item.getAccelerator() ), "the shortcut" );
            mf._full_screen_item.doClick();
            check( mf.fullScreen().isNoteShownForTest(), "a note says how to leave" );
            check( !mf._control_panel_item.isEnabled(), "there is no control panel to show" );
        } );
        settle( mf );
        onEventThread( () -> {
            mp.getControlPanel().zoomInX( 2f, 2f );
            mp.getControlPanel().displayedViewChanged();
            final int zoomed = mp.getCurrentTreePanel().getPreferredSize().width;
            press( mp, KeyEvent.VK_HOME );
            check( mf.fullScreen().isOn() && ( mp.getCurrentTreePanel().getPreferredSize().width < zoomed ),
                   "Home fits the tree and stays" );
            final KeyStroke k = mf._full_screen_item.getAccelerator();
            SwingUtilities.processKeyBindings( new KeyEvent( mp.getCurrentTreePanel(), KeyEvent.KEY_PRESSED,
                                                             System.currentTimeMillis(), k.getModifiers(),
                                                             k.getKeyCode(), KeyEvent.CHAR_UNDEFINED ) );
            check( !mf.fullScreen().isOn(), "the menu's shortcuts work without the menu bar" );
            check( !mf.fullScreen().isNoteShownForTest(), "the note goes with it" );
            check( mf._control_panel_item.isEnabled(), "the control panel can be hidden again" );
        } );
        settle( mf );
        onEventThread( () -> {
            mp.getControlPanel().zoomInX( 2f, 2f );
            mp.getControlPanel().displayedViewChanged();
            final int zoomed = mp.getCurrentTreePanel().getPreferredSize().width;
            press( mp, KeyEvent.VK_ESCAPE );
            check( mp.getCurrentTreePanel().getPreferredSize().width < zoomed, "Esc in the window fits the tree as ever" );
            check( screen._entered == 1, "and does nothing else" );
            mf.fullScreen().enter();
        } );
        until( () -> !mf.fullScreen().isNoteShownForTest(), 6000 );
        onEventThread( () -> check( mf.fullScreen().isOn() && !mf.fullScreen().isNoteShownForTest(),
                                    "the note goes by itself" ) );
    }

    private static void hiddenPanelStaysHidden( final MainFrame mf, final StandIn screen ) throws Exception {
        onEventThread( () -> {
            mf.getMainPanel().setControlPanelShown( false );
            mf.fullScreen().enter();
            check( !mf.getMainPanel().showControlPanelButtonForTest().isShowing(), "no strip in full screen" );
        } );
        settle( mf );
        onEventThread( () -> mf.fullScreen().leave() );
        settle( mf );
        onEventThread( () -> check( !mf.getMainPanel().isControlPanelShown()
                && mf.getMainPanel().showControlPanelButtonForTest().isShowing(), "hidden before, hidden after" ) );
    }

    private static void dialogs( final MainFrame mf, final StandIn screen ) throws Exception {
        final JDialog[] d = new JDialog[ 3 ];
        onEventThread( () -> {
            for( int i = 0; i < 2; ++i ) {
                d[ i ] = dialog( mf, i );
            }
            mf.fullScreen().enter();
            check( !d[ 0 ].isVisible() && !d[ 1 ].isVisible(), "open dialogs are put away" );
            d[ 1 ].dispose();
        } );
        settle( mf );
        onEventThread( () -> d[ 2 ] = dialog( mf, 2 ) );
        Thread.sleep( 400 );
        onEventThread( () -> {
            check( mf.fullScreen().isOn() && d[ 2 ].isVisible(), "a dialog opened there stays, and so do we" );
            screen._slow = true;
            mf.fullScreen().leave();
        } );
        Thread.sleep( 500 );
        onEventThread( () -> {
            check( !d[ 0 ].isVisible(), "nothing is shown on a screen that is going away" );
            mf.fullScreen().enter();
            check( screen._entered == 1, "nor can one go back to it" );
            screen._slow = false;
        } );
        until( () -> d[ 0 ].isVisible(), 3000 );
        onEventThread( () -> {
            check( d[ 0 ].isVisible() && d[ 2 ].isVisible(), "the dialogs are back" );
            check( !d[ 1 ].isVisible(), "but not one disposed of meanwhile" );
        } );
    }

    private static JDialog dialog( final MainFrame mf, final int i ) {
        final JDialog d = new JDialog( mf._window, "dialog " + i );
        d.setBounds( 100 + ( 60 * i ), 200, 160, 90 );
        d.setVisible( true );
        return d;
    }

    private static void windowsOfTheirOwn( final MainFrame mf, final StandIn screen ) throws Exception {
        final JFrame[] f = { null };
        onEventThread( () -> mf.fullScreen().enter() );
        settle( mf );
        onEventThread( () -> {
            f[ 0 ] = new JFrame( "a window of its own" );
            f[ 0 ].setBounds( 150, 150, 200, 100 );
            f[ 0 ].setVisible( true );
        } );
        until( () -> !mf.fullScreen().isOn() && f[ 0 ].isVisible(), 3000 );
        onEventThread( () -> {
            check( !mf.fullScreen().isOn(), "a window that could not stand in front leaves full screen" );
            check( f[ 0 ].isVisible(), "and is shown" );
            f[ 0 ].dispose();
        } );
    }

    private static void lastTabClosed( final MainFrame mf, final StandIn screen ) throws Exception {
        onEventThread( () -> {
            mf.fullScreen().enter();
            mf.getMainPanel().closeCurrentPane();
            check( !mf.fullScreen().isOn(), "nothing left to see: out of full screen" );
        } );
        settle( mf );
    }

    private static void noTree( final MainFrame mf, final StandIn screen ) throws Exception {
        onEventThread( () -> {
            mf._full_screen_item.doClick();
            check( !mf.fullScreen().isOn() && ( screen._entered == 0 ), "no full screen of nothing" );
        } );
    }

    private static void closedInFullScreen( final MainFrame mf, final StandIn screen ) throws Exception {
        onEventThread( () -> {
            mf.fullScreen().enter();
            mf.dispose();
            check( screen._left == 1, "a viewer closed in full screen gives the screen back" );
        } );
    }

    private static void embedded() throws Exception {
        onEventThread( () -> {
            final MainFrame viewer = MainFrameApplication.createEmbeddedInstance( new Phylogeny[] { tree( 12 ) },
                                                                                  new Configuration(), "embedded" );
            check( !viewer._full_screen_item.isEnabled()
                    && viewer._full_screen_item.getToolTipText().startsWith( "The window belongs to" ),
                   "greyed in an embedded viewer, with the reason" );
            viewer.fullScreen().enter();
            check( !viewer.fullScreen().isOn(), "and not to be had" );
            viewer.dispose();
        } );
    }

    private static void theRealScreen( final MainFrame mf, final StandIn unused ) throws Exception {
        final Rectangle[] before = { null };
        onEventThread( () -> {
            mf.fullScreen().setScreenForTest( null );
            check( mf._full_screen_item.isEnabled(), "Full Screen is on offer" );
            before[ 0 ] = mf._window.getBounds();
            mf.fullScreen().enter();
        } );
        Thread.sleep( 1500 );
        onEventThread( () -> {
            final Rectangle screen = mf._window.getGraphicsConfiguration().getBounds();
            final Point at = mf.getMainPanel().getCurrentScrollPane().getLocationOnScreen();
            final Dimension tree = mf.getMainPanel().getCurrentScrollPane().getSize();
            check( at.equals( screen.getLocation() ) && tree.equals( screen.getSize() ),
                   "the tree covers the real screen: " + at + " " + tree + " of " + screen );
            mf.fullScreen().leave();
        } );
        Thread.sleep( 1500 );
        onEventThread( () -> check( mf._window.getSize().equals( before[ 0 ].getSize() ),
                                    "the window is back at its size: " + before[ 0 ] + " -> " + mf._window.getBounds() ) );
        onEventThread( () -> check( !mf._window.isAlwaysOnTop(), "and no longer above all others" ) );
    }

    // ---- the scaffolding ----

    private interface Check {

        void run( MainFrame mf, StandIn screen ) throws Exception;
    }

    private interface Step {

        void run() throws Exception;
    }

    private static void inWindow( final Check check, final Phylogeny... trees ) throws Exception {
        final MainFrame[] mf = { null };
        final StandIn screen = new StandIn();
        SwingUtilities.invokeAndWait( () -> {
            mf[ 0 ] = MainFrameApplication.createInstance( trees, new Configuration(), "full screen" );
            mf[ 0 ].fullScreen().setScreenForTest( screen );
            mf[ 0 ]._full_screen_item.setEnabled( true );
        } );
        try {
            TestWindows.settle( mf[ 0 ]._window, WIDTH, HEIGHT );
            check.run( mf[ 0 ], screen );
        }
        finally {
            SwingUtilities.invokeAndWait( () -> {
                if ( !mf[ 0 ].isClosed() ) {
                    mf[ 0 ].dispose();
                }
            } );
        }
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

    /** Until the trees are fitted to the size the window has taken. */
    private static void settle( final MainFrame mf ) throws Exception {
        Thread.sleep( 250 ); // a late size report starts the wait again
        until( () -> mf.fullScreen().isSettledForTest(), 3000 );
        onEventThread( () -> {
        } );
    }

    private static void until( final java.util.function.BooleanSupplier done, final int ms ) throws Exception {
        final long end = System.currentTimeMillis() + ms;
        final boolean[] is = { false };
        while ( !is[ 0 ] && ( System.currentTimeMillis() < end ) ) {
            SwingUtilities.invokeAndWait( () -> is[ 0 ] = done.getAsBoolean() );
            Thread.sleep( 30 );
        }
    }

    private static void press( final MainPanel mp, final int key ) {
        final TreePanel tp = mp.getCurrentTreePanel();
        for( final KeyListener l : tp.getKeyListeners() ) {
            l.keyPressed( new KeyEvent( tp, KeyEvent.KEY_PRESSED, System.currentTimeMillis(), 0, key,
                                        KeyEvent.CHAR_UNDEFINED ) );
        }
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
            System.out.println( "  FullScreenTest: " + what );
            _ok = false;
        }
    }
}
