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

import java.awt.AWTEvent;
import java.awt.Component;
import java.awt.Dialog;
import java.awt.Dimension;
import java.awt.Frame;
import java.awt.GraphicsDevice;
import java.awt.Insets;
import java.awt.KeyboardFocusManager;
import java.awt.Rectangle;
import java.awt.Toolkit;
import java.awt.Window;
import java.awt.event.AWTEventListener;
import java.awt.event.ComponentAdapter;
import java.awt.event.ComponentEvent;
import java.awt.event.ComponentListener;
import java.awt.event.WindowEvent;
import java.beans.PropertyChangeListener;
import java.lang.reflect.InvocationHandler;
import java.lang.reflect.Proxy;
import java.util.ArrayList;
import java.util.List;

import javax.swing.BorderFactory;
import javax.swing.JFrame;
import javax.swing.JLabel;
import javax.swing.JLayeredPane;
import javax.swing.SwingUtilities;
import javax.swing.Timer;
import javax.swing.UIManager;

import com.formdev.flatlaf.ui.FlatTitlePane;

import org.forester.util.ForesterUtil;

/**
 * Full screen for one viewer: only the tree, over the whole screen. The menu bar (its shortcuts go on working), the
 * tabs and the control panel are put away, with the dialogs that were open, and all come back on leaving.
 * <p>
 * A dialog opened in full screen is owned by the viewer's window and stands in front of it. A window of its own
 * (node data, Tree Properties, a message without an owner) cannot: on macOS it stays on the desktop the full-screen
 * window covers, elsewhere it can open behind. So one that opens or is brought forward leaves full screen first.
 */
final class FullScreen {

    static final String  NOTE           = "Press Esc to leave full screen";
    private static final int NOTE_MS    = 3000;
    private static final int SETTLED_MS = 80;   // without a further resize
    private static final int GIVE_UP_MS = 4000; // for the window to have changed its size

    /** The part the platform does. */
    interface Screen {

        /** Why there is no full screen here, or null. */
        String refusal();

        void enter( JFrame window );

        void leave( JFrame window );

        /** Whether the window is out of it: a Mac takes most of a second. */
        boolean isOver( JFrame window );
    }

    private final MainFrame         _viewer;
    private Screen                  _screen;
    private boolean                 _on;
    private final List<Window>      _put_away  = new ArrayList<>();
    private final List<TreePanel>   _seen_whole = new ArrayList<>();
    private Window                  _opened;    // what made us leave: brought forward once we have
    private JLabel                  _note;
    private Timer                   _note_timer;
    private final Timer             _settled;
    private final Timer             _give_up;
    private final AWTEventListener  _windows   = this::windowEvent;
    private final ComponentListener _resized   = new ComponentAdapter() {

                                                   @Override
                                                   public void componentResized( final ComponentEvent e ) {
                                                       _settled.restart();
                                                   }
                                               };

    FullScreen( final MainFrame viewer ) {
        _viewer = viewer;
        _settled = new Timer( SETTLED_MS, e -> fit() );
        _settled.setRepeats( false );
        _give_up = new Timer( GIVE_UP_MS, e -> endTransition() );
        _give_up.setRepeats( false );
    }

    boolean isOn() {
        return _on;
    }

    /** Why full screen is not to be had, or null: the menu entry is greyed with it. */
    String refusal() {
        if ( _viewer._window == null ) {
            return "The window belongs to the program this viewer is part of";
        }
        return screen().refusal();
    }

    void toggle() {
        if ( _on ) {
            leave();
        }
        else {
            enter();
        }
    }

    /** Does nothing with no tree open: there would be nothing to see. */
    void enter() {
        if ( _on || ( refusal() != null ) || ( _viewer.getMainPanel().getCurrentTreePanel() == null )
                || !screen().isOver( _viewer._window ) ) {
            return;
        }
        _on = true;
        final MainPanel mp = _viewer.getMainPanel();
        startTransition();
        for( final Window w : _viewer._window.getOwnedWindows() ) {
            if ( w.isVisible() && ( w instanceof Dialog ) ) {
                _put_away.add( w );
                w.setVisible( false ); // one left on the desktop would draw macOS back to it
            }
        }
        setBarsShown( false );
        mp.setTreeOnly( true );
        _viewer.syncControlPanelItem();
        _viewer._window.validate();
        screen().enter( _viewer._window );
        Toolkit.getDefaultToolkit().addAWTEventListener( _windows, AWTEvent.WINDOW_EVENT_MASK );
        showNote();
        mp.getCurrentTreePanel().requestFocusInWindow();
        _settled.restart();
    }

    void leave() {
        if ( _on ) {
            screen().leave( _viewer._window );
            left();
        }
    }

    /** Puts everything back: full screen is over, by our own doing or the system's (the green button on a Mac). */
    private void left() {
        if ( !_on ) {
            return;
        }
        _on = false;
        Toolkit.getDefaultToolkit().removeAWTEventListener( _windows );
        removeNote();
        final MainPanel mp = _viewer.getMainPanel();
        startTransition();
        setBarsShown( true );
        mp.setTreeOnly( false );
        _viewer.syncControlPanelItem();
        _viewer._window.validate();
        if ( mp.getCurrentTreePanel() != null ) {
            mp.getCurrentTreePanel().requestFocusInWindow();
        }
        _settled.restart();
    }

    /** The menu bar and, on Windows, the title bar that holds it, which FlatLaf draws inside the window. No height
     *  rather than invisible: an invisible menu bar's shortcuts are dead. */
    private void setBarsShown( final boolean shown ) {
        final Dimension size = shown ? null : new Dimension( 0, 0 );
        _viewer._jmenubar.setPreferredSize( size );
        for( final Component c : _viewer._window.getLayeredPane().getComponents() ) {
            if ( c instanceof FlatTitlePane ) {
                c.setPreferredSize( size );
            }
        }
        _viewer._window.getRootPane().revalidate();
    }

    /** The viewer is closing: the screen goes back without it. */
    void dispose() {
        if ( _on ) {
            _on = false;
            Toolkit.getDefaultToolkit().removeAWTEventListener( _windows );
            screen().leave( _viewer._window );
        }
        _settled.stop();
        _give_up.stop();
        _put_away.clear();
        removeNote();
    }

    /** The trees seen whole now are fitted to each size the window takes until it has the one it is to have. */
    private void startTransition() {
        if ( !_give_up.isRunning() ) {
            _seen_whole.clear();
            _seen_whole.addAll( _viewer.getMainPanel().treesSeenWhole() );
            _viewer.getMainPanel().addComponentListener( _resized );
        }
        _give_up.restart();
    }

    private void fit() {
        if ( _viewer.isClosed() ) {
            return;
        }
        _viewer._window.validate();
        _viewer.getMainPanel().fitTrees( _seen_whole );
        placeNote();
        if ( !_on && !screen().isOver( _viewer._window ) && _give_up.isRunning() ) {
            _settled.restart(); // a window shown now would land on the screen that is going away
        }
        else if ( !_on ) {
            for( final Window w : _put_away ) {
                if ( w.isDisplayable() ) { // not one disposed of meanwhile
                    w.setVisible( true );
                }
            }
            _put_away.clear();
            _viewer.refreshOpenSettingsDialog(); // a tab may have been edited while it was away
            if ( _opened != null ) {
                if ( _opened.isDisplayable() ) {
                    _opened.setVisible( true );
                    _opened.toFront();
                }
                _opened = null;
            }
        }
    }

    private void endTransition() {
        _viewer.getMainPanel().removeComponentListener( _resized );
        _seen_whole.clear();
    }

    private void windowEvent( final AWTEvent e ) {
        if ( ( ( e.getID() == WindowEvent.WINDOW_OPENED ) || ( e.getID() == WindowEvent.WINDOW_ACTIVATED ) )
                && ( ( e.getSource() instanceof Frame ) || ( e.getSource() instanceof Dialog ) )
                && !standsInFront( ( Window ) e.getSource() ) ) {
            _opened = ( Window ) e.getSource();
            if ( _opened instanceof Frame ) { // not a dialog: hiding a modal one answers it
                _opened.setVisible( false );
            }
            SwingUtilities.invokeLater( this::leave );
        }
    }

    private boolean standsInFront( final Window w ) {
        for( Window o = w; o != null; o = o.getOwner() ) {
            if ( o == _viewer._window ) {
                return true;
            }
        }
        return false;
    }

    // ---- how to get out, said for a moment at the top of the screen ----

    private void showNote() {
        _note = new JLabel( NOTE );
        _note.setOpaque( true );
        _note.setBackground( UIManager.getColor( "ToolTip.background" ) );
        _note.setForeground( UIManager.getColor( "ToolTip.foreground" ) );
        _note.setBorder( BorderFactory.createCompoundBorder(
                BorderFactory.createLineBorder( UIManager.getColor( "Component.borderColor" ) ),
                BorderFactory.createEmptyBorder( 8, 16, 8, 16 ) ) );
        _viewer._window.getLayeredPane().add( _note, JLayeredPane.POPUP_LAYER );
        placeNote();
        _note_timer = new Timer( NOTE_MS, e -> removeNote() );
        _note_timer.setRepeats( false );
        _note_timer.start();
    }

    private void placeNote() {
        if ( _note != null ) {
            final Dimension d = _note.getPreferredSize();
            _note.setBounds( ( _viewer._window.getLayeredPane().getWidth() - d.width ) / 2, 24, d.width, d.height );
        }
    }

    private void removeNote() {
        if ( _note != null ) {
            _note_timer.stop();
            final JLayeredPane pane = _viewer._window.getLayeredPane();
            pane.remove( _note );
            pane.repaint( _note.getBounds() );
            _note = null;
        }
    }

    boolean isNoteShownForTest() {
        return _note != null;
    }

    boolean isSettledForTest() {
        return !_settled.isRunning();
    }

    void setScreenForTest( final Screen screen ) {
        _screen = screen;
    }

    // ---- the platforms ----

    private Screen screen() {
        if ( _screen == null ) {
            _screen = ForesterUtil.isMac() ? new MacScreen()
                    : ForesterUtil.isWindows() ? new CoveringScreen() : new DeviceScreen();
        }
        return _screen;
    }

    /**
     * Windows: the window itself, its frame outside the screen. Java's full screen there minimises the window as soon
     * as a dialog takes the focus, and leaves the frame's width of the desktop in view. The taskbar stays above any
     * window not itself kept on top; this one is only while the program is the active one, or it would cover
     * whatever the user turns to.
     */
    private static final class CoveringScreen implements Screen {

        private Rectangle                    _before;
        private int                          _state;
        private final PropertyChangeListener _active = e -> SwingUtilities.invokeLater( this::aboveTaskbar );
        private JFrame                       _window;

        @Override
        public String refusal() {
            return null;
        }

        @Override
        public void enter( final JFrame window ) {
            final Rectangle screen = window.getGraphicsConfiguration().getBounds(); // the one the window is on
            _state = window.getExtendedState();
            window.setExtendedState( Frame.NORMAL );
            _before = window.getBounds();
            final Insets frame = window.getInsets();
            window.setBounds( screen.x - frame.left, screen.y - frame.top, screen.width + frame.left + frame.right,
                              screen.height + frame.top + frame.bottom );
            _window = window;
            KeyboardFocusManager.getCurrentKeyboardFocusManager().addPropertyChangeListener( "activeWindow", _active );
            aboveTaskbar();
        }

        /** Later, not at the event: from one of our windows to another there is none active for a moment. */
        private void aboveTaskbar() {
            if ( _window != null ) {
                _window.setAlwaysOnTop(
                        KeyboardFocusManager.getCurrentKeyboardFocusManager().getActiveWindow() != null );
            }
        }

        @Override
        public void leave( final JFrame window ) {
            _window = null;
            KeyboardFocusManager.getCurrentKeyboardFocusManager().removePropertyChangeListener( "activeWindow", _active );
            window.setAlwaysOnTop( false );
            window.setBounds( _before );
            window.setExtendedState( _state );
        }

        @Override
        public boolean isOver( final JFrame window ) {
            return true;
        }
    }

    /** Linux: the window manager's own full screen. */
    private static final class DeviceScreen implements Screen {

        private GraphicsDevice _device;

        @Override
        public String refusal() {
            return null;
        }

        @Override
        public void enter( final JFrame window ) {
            _device = window.getGraphicsConfiguration().getDevice(); // the screen the window is on
            _device.setFullScreenWindow( window );
        }

        @Override
        public void leave( final JFrame window ) {
            if ( ( _device != null ) && ( _device.getFullScreenWindow() == window ) ) {
                _device.setFullScreenWindow( null );
            }
            _device = null;
        }

        @Override
        public boolean isOver( final JFrame window ) {
            return true;
        }
    }

    /**
     * macOS's own full screen, as by the green button. Java's GraphicsDevice captures the display instead, above every
     * dialog. The classes asked are the JDK's own and must be exported to us: the application and the jar's manifest
     * do ({@code --add-exports java.desktop/com.apple.eawt=ALL-UNNAMED}).
     */
    private final class MacScreen implements Screen {

        private boolean _listening;
        private boolean _is_full;       // by whomever
        private boolean _by_us;
        private boolean _out_once_in;   // asked to leave on the way in, when macOS ignores it

        @Override
        public String refusal() {
            try {
                Class.forName( "com.apple.eawt.Application" ).getMethod( "getApplication" ).invoke( null );
                return null;
            }
            catch ( final ReflectiveOperationException | LinkageError e ) {
                return "Not available the way this Archaeopteryx was started: the window's green button gives a full "
                        + "screen with the menus";
            }
        }

        @Override
        public void enter( final JFrame window ) {
            listen( window );
            _by_us = !_is_full;
            if ( _by_us ) {
                toggle( window );
            }
        }

        @Override
        public void leave( final JFrame window ) {
            if ( _by_us && _is_full ) {
                toggle( window );
            }
            else if ( _by_us ) {
                _out_once_in = true;
            }
        }

        @Override
        public boolean isOver( final JFrame window ) {
            return !_by_us;
        }

        private void toggle( final JFrame window ) {
            try {
                final Class<?> app = Class.forName( "com.apple.eawt.Application" );
                app.getMethod( "requestToggleFullScreen", Window.class )
                        .invoke( app.getMethod( "getApplication" ).invoke( null ), window );
            }
            catch ( final ReflectiveOperationException e ) {
                throw new IllegalStateException( e );
            }
        }

        private void listen( final JFrame window ) {
            if ( _listening ) {
                return;
            }
            _listening = true;
            _is_full = window.getBounds().equals( window.getGraphicsConfiguration().getBounds() );
            final InvocationHandler told = ( proxy, method, args ) -> {
                switch ( method.getName() ) {
                    case "windowEnteredFullScreen":
                        _is_full = true;
                        if ( _out_once_in ) {
                            _out_once_in = false;
                            toggle( window );
                        }
                        return null;
                    case "windowExitedFullScreen":
                        _is_full = false;
                        _by_us = false;
                        left(); // the user took the window out of it by the system's own means
                        return null;
                    case "equals":
                        return proxy == args[ 0 ];
                    case "hashCode":
                        return System.identityHashCode( proxy );
                    case "toString":
                        return "FullScreen listener";
                    default:
                        return null;
                }
            };
            try {
                final Class<?> listener = Class.forName( "com.apple.eawt.FullScreenListener" );
                Class.forName( "com.apple.eawt.FullScreenUtilities" )
                        .getMethod( "addFullScreenListenerTo", Window.class, listener )
                        .invoke( null, window, Proxy.newProxyInstance( FullScreen.class.getClassLoader(),
                                                                       new Class<?>[] { listener }, told ) );
            }
            catch ( final ReflectiveOperationException e ) {
                throw new IllegalStateException( e );
            }
        }
    }
}
