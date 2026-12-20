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
import java.awt.Graphics2D;
import java.awt.GraphicsEnvironment;
import java.awt.Rectangle;
import java.awt.Toolkit;
import java.awt.event.InputEvent;
import java.awt.event.KeyEvent;
import java.awt.event.MouseEvent;
import java.awt.event.MouseWheelEvent;
import java.awt.image.BufferedImage;
import java.util.Arrays;

import javax.swing.JButton;
import javax.swing.SwingUtilities;

import org.forester.phylogeny.Phylogeny;

/**
 * A zoom or rotation step the USER asks for is shown in in-between frames and ends exactly where the single jump ends
 * ({@link TreePanel#moveView}; Christian, 2026-12-18). Entered where the user enters: wheel, mouse and key events are
 * POSTED to the event queue, so they are handled as input; time is a clock of the test's own and each frame is asked
 * for by hand. In root left, circular and unrooted: a wheel notch starts a move and changes nothing yet; frames lie strictly
 * between start and end and go one way; the end is the jump's state to the digit AND its picture to the pixel; a second
 * notch, a key or Fit first finishes the move; a zoom button pressed moves, the same button driven by code jumps;
 * Shift + notch and the S key rotate a circular tree through in-between angles; a trackpad's parts and a pinch are
 * never moves; a tree over the tip bound jumps; frames that of late take over half a move's time switch moves of their kind (zoom, rotation) off for
 * {@link TreePanel#SMOOTH_OFF_MS}; a move whose tab is no longer in front is dropped; the listener that watches for
 * other input is gone whenever no move is under way. Headful; a green no-op headless.
 */
public final class SmoothMoveTest {

    public static void main( final String[] args ) {
        final boolean ok = test();
        System.out.println( "SmoothMove: " + ( ok ? "OK." : "FAILED." ) );
        System.exit( ok ? 0 : 1 );
    }

    private static final long[]  NOW = { 1000000000L };
    private static final boolean[] OK = { true };
    private static MainFrame     MF;
    private static TreePanel     TP;
    private static ControlPanel  CP;

    public static boolean test() {
        if ( GraphicsEnvironment.isHeadless() ) {
            return true;
        }
        OK[ 0 ] = true;
        try {
            final Phylogeny phy = Phylogeny.createInstanceFromNhxString( tree( 40 ) );
            SwingUtilities.invokeAndWait( () -> {
                MF = MainFrameApplication.createInstance( new Phylogeny[] {}, new Configuration(), "smooth move" );
                MF._window.setSize( 900, 700 );
                AptxUtil.addPhylogeniesToTabs( new Phylogeny[] { phy }, "t", "t", MF.getConfiguration(), MF.getMainPanel() );
            } );
            TestWindows.settle( MF._window, 900, 700 );
            edt( () -> {
                TP = MF.getMainPanel().getCurrentTreePanel();
                CP = TP.getControlPanel();
                TP.setSmoothClockForTest( () -> NOW[ 0 ], true );
                check( "precondition, nothing watches before any move", !TP.smoothInputWatchedForTest() );
            } );
            for( final LayoutIcon.Kind kind : new LayoutIcon.Kind[] { LayoutIcon.Kind.ROOT_LEFT, LayoutIcon.Kind.CIRCULAR, LayoutIcon.Kind.UNROOTED } ) {
                run( kind );
            }
            bounds();
            edt( () -> TP.setSmoothClockForTest( null, false ) );
        }
        catch ( final Throwable e ) {
            e.printStackTrace();
            OK[ 0 ] = false;
        }
        finally {
            try {
                SwingUtilities.invokeAndWait( () -> {
                    if ( MF != null ) {
                        MF.dispose();
                    }
                } );
            }
            catch ( final Exception e ) {
                // closing only
            }
        }
        return OK[ 0 ];
    }

    private static void run( final LayoutIcon.Kind kind ) throws Exception {
        final boolean radial = kind != LayoutIcon.Kind.ROOT_LEFT;
        final String at = kind + ": ";
        final double[][] s = new double[ 8 ][];
        final BufferedImage[] img = new BufferedImage[ 4 ];
        edt( () -> {
            CP.getLayoutButton( kind ).doClick();
            MF._window.validate();
            whole();
            s[ 0 ] = state();
            // the jump, asked for by code: no move, and the state and picture every move must end on
            TP.mouseWheelMoved( wheel( 0, -1 ) );
            check( at + "a notch asked for by code is a jump", !TP.smoothMoveUnderWayForTest() );
            s[ 1 ] = state();
            img[ 1 ] = picture();
            TP.mouseWheelMoved( wheel( 0, -1 ) );
            s[ 2 ] = state();
            img[ 2 ] = picture();
            check( at + "precondition, a notch zooms, and a second one further: " + zoom( s[ 0 ] ) + " " + zoom( s[ 1 ] ) + " " + zoom( s[ 2 ] ),
                   ( zoom( s[ 1 ] ) > ( zoom( s[ 0 ] ) * 1.04 ) ) && ( zoom( s[ 2 ] ) > ( zoom( s[ 1 ] ) * 1.04 ) ) );
            whole();
            check( at + "precondition, Fit brings the start back", Arrays.equals( state(), s[ 0 ] ) );
        } );
        // ---- a notch from the wheel: a move, nothing changed yet ----
        post( wheel( 0, -1 ) );
        edt( () -> {
            check( at + "a notch from the wheel starts a move", TP.smoothMoveUnderWayForTest() );
            check( at + "which has changed nothing yet", Arrays.equals( state(), s[ 0 ] ) );
            check( at + "and watches for other input", TP.smoothInputWatchedForTest() );
            final int frames = TP.smoothFramesForTest();
            frame( 40 );
            final double a = zoom( state() );
            check( at + "a frame lies strictly between start and end, got " + a + " in " + zoom( s[ 0 ] ) + " .. " + zoom( s[ 1 ] ),
                   ( a > zoom( s[ 0 ] ) ) && ( a < zoom( s[ 1 ] ) ) && TP.smoothMoveUnderWayForTest() );
            frame( 40 );
            final double b = zoom( state() );
            check( at + "the next one further on, got " + b + " after " + a, ( b > a ) && ( b <= zoom( s[ 1 ] ) ) );
            // slowing into the end: the first third of the time covers more than a third of the way
            check( at + "the move slows into its end: a third of the time, " + ( ( a - zoom( s[ 0 ] ) ) / ( zoom( s[ 1 ] ) - zoom( s[ 0 ] ) ) ) + " of the way",
                   ( ( a - zoom( s[ 0 ] ) ) / ( zoom( s[ 1 ] ) - zoom( s[ 0 ] ) ) ) > 0.45 );
            frame( 0 );
            check( at + "no time, no frame", ( zoom( state() ) == b ) && ( TP.smoothFramesForTest() == ( frames + 2 ) ) );
            frame( TreePanel.SMOOTH_MS );
            check( at + "when its time is up the move is over", !TP.smoothMoveUnderWayForTest() );
            check( at + "on the jump's own state, to the digit: " + Arrays.toString( state() ) + " / " + Arrays.toString( s[ 1 ] ), Arrays.equals( state(), s[ 1 ] ) );
            check( at + "and its picture, to the pixel (" + differing( picture(), img[ 1 ] ) + " differ)", differing( picture(), img[ 1 ] ) == 0 );
            check( at + "and no longer watches", !TP.smoothInputWatchedForTest() );
            frame( 50 );
            check( at + "a frame asked for after the end does nothing", Arrays.equals( state(), s[ 1 ] ) );
            whole();
        } );
        // ---- a second notch during the move: the first is finished, the second starts from its end ----
        post( wheel( 0, -1 ) );
        edt( () -> frame( 40 ) );
        post( wheel( 0, -1 ) );
        edt( () -> {
            check( at + "a second notch finishes the first and starts from its end: " + Arrays.toString( state() ) + " / " + Arrays.toString( s[ 1 ] ), TP.smoothMoveUnderWayForTest() && Arrays.equals( state(), s[ 1 ] ) );
            frame( 40 );
            check( at + "its frames lie beyond the first notch", ( zoom( state() ) > zoom( s[ 1 ] ) ) && ( zoom( state() ) < zoom( s[ 2 ] ) ) );
            frame( TreePanel.SMOOTH_MS );
            check( at + "two notches end where two jumps end, to the digit", !TP.smoothMoveUnderWayForTest() && Arrays.equals( state(), s[ 2 ] ) );
            check( at + "and to the pixel (" + differing( picture(), img[ 2 ] ) + " differ)", differing( picture(), img[ 2 ] ) == 0 );
            whole();
        } );
        // ---- a step asked for by code during a move: the move is finished first, then the step is a jump ----
        post( wheel( 0, -1 ) );
        edt( () -> {
            frame( 40 );
            TP.mouseWheelMoved( wheel( 0, -1 ) );
            check( at + "a step by code during a move ends where two jumps end: " + Arrays.toString( state() ) + " / " + Arrays.toString( s[ 2 ] ),
                   !TP.smoothMoveUnderWayForTest() && Arrays.equals( state(), s[ 2 ] ) );
            whole();
        } );
        // ---- a pinch during a move: the move is finished first ----
        post( wheel( 0, -1 ) );
        edt( () -> {
            frame( 40 );
            TP.zoomByPinch( 0.02 );
            check( at + "a pinch during a move finishes it and zooms on from its end, got " + zoom( state() ) + " after " + zoom( s[ 1 ] ),
                   !TP.smoothMoveUnderWayForTest() && ( zoom( state() ) > zoom( s[ 1 ] ) ) );
            frame( TreePanel.SMOOTH_MS );
            whole();
        } );
        // ---- a press of the mouse finishes the move (a press on the empty corner of the panel does nothing else) ----
        post( wheel( 0, -1 ) );
        edt( () -> frame( 40 ) );
        post( new MouseEvent( TP, MouseEvent.MOUSE_PRESSED, System.currentTimeMillis(), InputEvent.BUTTON1_DOWN_MASK, TP.getVisibleRect().x + TP.getVisibleRect().width - 3,
                              TP.getVisibleRect().y + TP.getVisibleRect().height - 3, 1, false, MouseEvent.BUTTON1 ) );
        post( new MouseEvent( TP, MouseEvent.MOUSE_RELEASED, System.currentTimeMillis(), 0, TP.getVisibleRect().x + TP.getVisibleRect().width - 3,
                              TP.getVisibleRect().y + TP.getVisibleRect().height - 3, 1, false, MouseEvent.BUTTON1 ) );
        edt( () -> {
            check( at + "a mouse press finishes the move where the jump ends: " + Arrays.toString( state() ) + " / " + Arrays.toString( s[ 1 ] ), !TP.smoothMoveUnderWayForTest() && Arrays.equals( state(), s[ 1 ] ) );
            check( at + "and the listener is gone", !TP.smoothInputWatchedForTest() );
            whole();
        } );
        // ---- Shift, Ctrl, Alt held (they repeat as key presses where held keys repeat) do not finish the move ----
        post( wheel( 0, -1 ) );
        edt( () -> {
            frame( 40 );
            for( final int code : new int[] { KeyEvent.VK_SHIFT, KeyEvent.VK_CONTROL, KeyEvent.VK_ALT, KeyEvent.VK_META } ) {
                key( code, KeyEvent.CHAR_UNDEFINED );
                check( at + "a modifier key (" + code + ") held leaves the move running", TP.smoothMoveUnderWayForTest() );
            }
            frame( TreePanel.SMOOTH_MS );
            check( at + "which ends as ever", !TP.smoothMoveUnderWayForTest() && Arrays.equals( state(), s[ 1 ] ) );
            whole();
        } );
        // ---- a key finishes the move ----
        post( wheel( 0, -1 ) );
        edt( () -> {
            frame( 40 );
            key( KeyEvent.VK_F20, KeyEvent.CHAR_UNDEFINED );
            check( at + "a key pressed finishes the move where the jump ends", !TP.smoothMoveUnderWayForTest() && Arrays.equals( state(), s[ 1 ] ) );
            whole();
        } );
        // ---- Fit during a move: the move is finished first, then the fit ----
        post( wheel( 0, -1 ) );
        edt( () -> {
            frame( 40 );
            whole();
            check( at + "Fit during a move leaves the fitted view", !TP.smoothMoveUnderWayForTest() && Arrays.equals( state(), s[ 0 ] ) );
            frame( TreePanel.SMOOTH_MS );
            check( at + "and the move does not come back", Arrays.equals( state(), s[ 0 ] ) );
        } );
        // ---- a notch out: the frames go the other way ----
        post( wheel( 0, 1 ) );
        edt( () -> {
            frame( 40 );
            check( at + "a notch out moves out, got " + zoom( state() ) + " from " + zoom( s[ 0 ] ), TP.smoothMoveUnderWayForTest() && ( zoom( state() ) < zoom( s[ 0 ] ) ) );
            frame( TreePanel.SMOOTH_MS );
            final double[] out = state();
            whole();
            TP.mouseWheelMoved( wheel( 0, 1 ) );
            check( at + "and ends where the jump out ends", Arrays.equals( state(), out ) );
            whole();
        } );
        // ---- a trackpad's parts and a pinch are frames already: never a move ----
        post( wheelPart( -0.25 ) );
        edt( () -> {
            check( at + "a part of a notch is no move, and zooms at once", !TP.smoothMoveUnderWayForTest() && ( zoom( state() ) > zoom( s[ 0 ] ) ) );
            TP.forgetWheelPartsForTest();
            whole();
            TP.zoomByPinch( 0.02 );
            check( at + "a pinch is no move", !TP.smoothMoveUnderWayForTest() && ( zoom( state() ) > zoom( s[ 0 ] ) ) );
            whole();
        } );
        // ---- the buttons ----
        final JButton y_in = CP.getZoomInYButtonForTest(), x_in = CP.getZoomInXButtonForTest();
        edt( () -> {
            y_in.doClick();
            check( at + "a button driven by code jumps", !TP.smoothMoveUnderWayForTest() );
            s[ 3 ] = state();
            img[ 3 ] = picture();
            check( at + "precondition, Y+ zooms", zoom( s[ 3 ] ) > zoom( s[ 0 ] ) || ( s[ 3 ][ 1 ] > s[ 0 ][ 1 ] ) );
            whole();
            x_in.doClick();
            s[ 4 ] = state();
            check( at + "precondition, X+ changes the view (in a radial layout it rotates)", !Arrays.equals( s[ 4 ], s[ 0 ] ) && ( !radial || ( s[ 4 ][ 4 ] != s[ 0 ][ 4 ] ) ) );
            whole();
            TP.setStartingAngle( s[ 0 ][ 4 ] );
            check( at + "precondition, back at the start", Arrays.equals( state(), s[ 0 ] ) );
        } );
        press( y_in );
        edt( () -> {
            check( at + "Y+ pressed starts a move, nothing changed yet", TP.smoothMoveUnderWayForTest() && Arrays.equals( state(), s[ 0 ] ) );
            frame( 50 );
            check( at + "its frame lies between", !Arrays.equals( state(), s[ 0 ] ) && !Arrays.equals( state(), s[ 3 ] ) );
            frame( TreePanel.SMOOTH_MS );
            check( at + "and it ends where the click by code ends, to the digit", !TP.smoothMoveUnderWayForTest() && Arrays.equals( state(), s[ 3 ] ) );
            check( at + "and to the pixel (" + differing( picture(), img[ 3 ] ) + " differ)", differing( picture(), img[ 3 ] ) == 0 );
            whole();
        } );
        press( x_in );
        edt( () -> {
            check( at + "X+ pressed starts a move", TP.smoothMoveUnderWayForTest() && Arrays.equals( state(), s[ 0 ] ) );
            frame( 50 );
            if ( radial ) {
                check( at + "which turns the tree through an angle in between, got " + state()[ 4 ] + " in " + s[ 0 ][ 4 ] + " .. " + s[ 4 ][ 4 ],
                       ( state()[ 4 ] > s[ 0 ][ 4 ] ) && ( state()[ 4 ] < s[ 4 ][ 4 ] ) && ( zoom( state() ) == zoom( s[ 0 ] ) ) );
            }
            frame( TreePanel.SMOOTH_MS );
            check( at + "and ends where the click by code ends", !TP.smoothMoveUnderWayForTest() && Arrays.equals( state(), s[ 4 ] ) );
            whole();
            TP.setStartingAngle( s[ 0 ][ 4 ] );
        } );
        if ( radial ) {
            // ---- Shift + notch and the S key rotate through in-between angles ----
            edt( () -> {
                TP.mouseWheelMoved( wheel( InputEvent.SHIFT_DOWN_MASK, -1 ) );
                s[ 5 ] = state();
                check( at + "precondition, Shift + notch rotates", s[ 5 ][ 4 ] != s[ 0 ][ 4 ] );
                TP.setStartingAngle( s[ 0 ][ 4 ] );
            } );
            post( wheel( InputEvent.SHIFT_DOWN_MASK, -1 ) );
            edt( () -> {
                check( at + "Shift + notch from the wheel starts a move", TP.smoothMoveUnderWayForTest() && ( state()[ 4 ] == s[ 0 ][ 4 ] ) );
                frame( 50 );
                check( at + "through an angle in between", ( state()[ 4 ] != s[ 0 ][ 4 ] ) && ( state()[ 4 ] != s[ 5 ][ 4 ] )
                        && ( Math.abs( state()[ 4 ] - s[ 0 ][ 4 ] ) < Math.abs( s[ 5 ][ 4 ] - s[ 0 ][ 4 ] ) ) );
                frame( TreePanel.SMOOTH_MS );
                check( at + "ending on the jump's angle, to the digit", Arrays.equals( state(), s[ 5 ] ) );
                TP.setStartingAngle( s[ 0 ][ 4 ] );
            } );
            // ---- the S key: by code a jump; pressed, a move ----
            edt( () -> {
                for( final java.awt.event.KeyListener l : TP.getKeyListeners() ) {
                    l.keyPressed( new KeyEvent( TP, KeyEvent.KEY_PRESSED, System.currentTimeMillis(), 0, KeyEvent.VK_S, 's' ) );
                }
                s[ 6 ] = state();
                check( at + "precondition, the S key by code rotates at once", !TP.smoothMoveUnderWayForTest() && ( s[ 6 ][ 4 ] != s[ 0 ][ 4 ] ) );
                TP.setStartingAngle( s[ 0 ][ 4 ] );
                NOW[ 0 ] += 1000 * 1000000L; // the next press is not this key held
            } );
            // (a posted key goes to whichever window has the keyboard: none when the test runs behind other programs.
            // Dispatched past the focus manager it would reach the panel, but would not be "the event being handled")
            edt( () -> TP.requestFocusInWindow() );
            pause();
            final boolean[] owner = { false };
            edt( () -> owner[ 0 ] = MF._window.isFocused() && TP.isFocusOwner() );
            if ( !owner[ 0 ] ) {
                System.out.println( "  [SmoothMoveTest] NOT CHECKED (" + kind + "): the S key pressed turns the tree in in-between frames -- the window does not have the keyboard" );
            }
            else {
                pause();
                post( new KeyEvent( TP, KeyEvent.KEY_PRESSED, System.currentTimeMillis(), 0, KeyEvent.VK_S, 's' ) );
                pause();
                edt( () -> {
                    if ( keyboard( kind ) ) {
                        check( at + "the S key pressed starts a move", TP.smoothMoveUnderWayForTest() && ( state()[ 4 ] == s[ 0 ][ 4 ] ) );
                        frame( 50 );
                        check( at + "through an angle in between", ( state()[ 4 ] != s[ 0 ][ 4 ] ) && ( state()[ 4 ] != s[ 6 ][ 4 ] ) );
                        frame( TreePanel.SMOOTH_MS );
                        check( at + "ending on the jump's angle", Arrays.equals( state(), s[ 6 ] ) );
                    }
                    TP.finishSmoothMove();
                    TP.setStartingAngle( s[ 0 ][ 4 ] );
                } );
                // a held S repeats faster than a move lasts: its repeats are jumps (a turn smooth enough at that rate)
                // (170 ms have passed since that press: the two frames above)
                pause();
                post( new KeyEvent( TP, KeyEvent.KEY_PRESSED, System.currentTimeMillis(), 0, KeyEvent.VK_S, 's' ) );
                pause();
                edt( () -> {
                    if ( keyboard( kind ) ) {
                        check( at + "S again 170 ms later (held) is a jump", !TP.smoothMoveUnderWayForTest() && ( state()[ 4 ] == s[ 6 ][ 4 ] ) );
                    }
                    TP.finishSmoothMove();
                    TP.setStartingAngle( s[ 0 ][ 4 ] );
                    NOW[ 0 ] += TreePanel.ROTATE_KEY_HELD_MS * 1000000L;
                } );
                pause();
                post( new KeyEvent( TP, KeyEvent.KEY_PRESSED, System.currentTimeMillis(), 0, KeyEvent.VK_S, 's' ) );
                pause();
                edt( () -> {
                    if ( keyboard( kind ) ) {
                        check( at + "S again " + TreePanel.ROTATE_KEY_HELD_MS + " ms after that is a move", TP.smoothMoveUnderWayForTest() );
                    }
                    TP.finishSmoothMove();
                    TP.setStartingAngle( s[ 0 ][ 4 ] );
                } );
                // the tree keeps the keyboard through a move's frames and its end (each layout takes the scroll pane
                // out of its parent and puts it back, which hands the keyboard on)
                edt( () -> TP.requestFocusInWindow() );
                pause();
                post( wheel( 0, -1 ) );
                edt( () -> frame( 40 ) );
                pause();
                edt( () -> {
                    if ( MF._window.isFocused() || keyboard( kind ) ) {
                        check( at + "the tree has the keyboard after a frame of a move", TP.isFocusOwner() );
                    }
                    frame( TreePanel.SMOOTH_MS );
                } );
                pause();
                edt( () -> {
                    if ( MF._window.isFocused() || keyboard( kind ) ) {
                        check( at + "and after its end", TP.isFocusOwner() );
                    }
                    whole();
                } );
            }
        }
    }

    /** The bounds: the tip count, slow frames, a tab no longer in front. */
    private static void bounds() throws Exception {
        final double[][] s = new double[ 2 ][];
        edt( () -> {
            CP.getLayoutButton( LayoutIcon.Kind.ROOT_LEFT ).doClick();
            MF._window.validate();
            whole();
            s[ 0 ] = state();
            TP.mouseWheelMoved( wheel( 0, -1 ) );
            s[ 1 ] = state();
            whole();
            // (through the getter: a constant is compiled INTO this class)
            check( "the bound is 20,000 tips, got " + TP.smoothMaxTipsForTest(), TP.smoothMaxTipsForTest() == 20000 );
            TP.setSmoothMaxTipsForTest( 39 ); // the tree has 40
        } );
        post( wheel( 0, -1 ) );
        edt( () -> {
            check( "a tree over the tip bound jumps", !TP.smoothMoveUnderWayForTest() && Arrays.equals( state(), s[ 1 ] ) );
            whole();
            TP.setSmoothMaxTipsForTest( 40 );
        } );
        post( wheel( 0, -1 ) );
        edt( () -> {
            check( "a tree AT the bound moves", TP.smoothMoveUnderWayForTest() );
            TP.finishSmoothMove();
            check( "finishing by hand ends on the jump's state", Arrays.equals( state(), s[ 1 ] ) );
            whole();
            TP.setSmoothMaxTipsForTest( 0 );
            check( "the bound is back at 20,000 tips", TP.smoothMaxTipsForTest() == 20000 );
        } );
        // ---- the off switch: the frames of late (a running mean, a new frame a fifth) over HALF a move's time ----
        final int limit = TreePanel.SMOOTH_MS / 2;
        // a very slow frame among fast ones, move after move, and a move cut short after its one slow frame: never off
        for( int i = 0; i < 4; ++i ) {
            move( limit + 20, 5, 5 );
            move( limit + 30 ); // (cut short after its one frame, as by the next notch of a wheel turned steadily)
            move( 5, 5, 5 );
        }
        post( wheel( 0, -1 ) );
        edt( () -> {
            check( "slow frames among fast ones switch nothing off", TP.smoothMoveUnderWayForTest() );
            TP.finishSmoothMove();
            whole();
            TP.setSmoothClockForTest( () -> NOW[ 0 ], true );
        } );
        // frames of exactly half the move's time, for ever: the mean never passes it
        for( int i = 0; i < 40; ++i ) {
            move( limit );
        }
        post( wheel( 0, -1 ) );
        edt( () -> {
            check( "frames of exactly half a move's time: still moving", TP.smoothMoveUnderWayForTest() );
            TP.finishSmoothMove();
            whole();
            TP.setSmoothClockForTest( () -> NOW[ 0 ], true );
        } );
        // every frame slow: off once the mean has passed the limit, and not a frame sooner
        final int slow = limit + 10, slow_frames = framesUntilOff( slow, limit );
        check( "the fixture needs several slow frames (" + slow_frames + ")", ( slow_frames >= 4 ) && ( slow_frames <= 20 ) );
        for( int i = 0; i < ( slow_frames - 1 ); ++i ) {
            move( slow );
        }
        post( wheel( 0, -1 ) );
        edt( () -> {
            check( "one frame short of the limit a notch still moves", TP.smoothMoveUnderWayForTest() );
            frame( 20 );
            NOW[ 0 ] += slow * 1000000L;
        } );
        edt( () -> {
            NOW[ 0 ] -= slow * 1000000L;
            check( "the frame that takes the mean past the limit ends the move on the jump's state", !TP.smoothMoveUnderWayForTest() && Arrays.equals( state(), s[ 1 ] ) );
            whole();
        } );
        post( wheel( 0, -1 ) );
        edt( () -> {
            check( "and the next notch jumps", !TP.smoothMoveUnderWayForTest() && Arrays.equals( state(), s[ 1 ] ) );
            whole();
            NOW[ 0 ] += ( TreePanel.SMOOTH_OFF_MS - 2000 ) * 1000000L; // (the switch was thrown `slow` ms into that frame)
        } );
        post( wheel( 0, -1 ) );
        edt( () -> {
            check( "still a jump just before the time is up", !TP.smoothMoveUnderWayForTest() );
            whole();
            NOW[ 0 ] += ( 2000 + slow ) * 1000000L;
        } );
        post( wheel( 0, -1 ) );
        edt( () -> {
            check( "after " + TreePanel.SMOOTH_OFF_MS + " ms a notch moves again", TP.smoothMoveUnderWayForTest() );
            TP.finishSmoothMove();
            whole();
        } );
        // and the mean began anew: it takes as many slow frames again
        for( int i = 0; i < ( slow_frames - 1 ); ++i ) {
            move( slow );
        }
        post( wheel( 0, -1 ) );
        edt( () -> {
            check( "after the pause the slow frames are counted from nought", TP.smoothMoveUnderWayForTest() );
            TP.finishSmoothMove();
            whole();
            TP.setSmoothClockForTest( () -> NOW[ 0 ], true );
        } );
        // ---- a button HELD: one chain of steps, each begun by the move as the last ends; let go, it ends with its step ----
        final javax.swing.JButton y_plus = CP.getZoomInYButtonForTest();
        final double[][] held = new double[ 4 ][];
        edt( () -> {
            whole();
            TP.setSmoothClockForTest( () -> NOW[ 0 ], true );
            held[ 0 ] = state();
            y_plus.doClick();
            held[ 1 ] = state();
            y_plus.doClick();
            held[ 2 ] = state();
            y_plus.doClick();
            held[ 3 ] = state();
            check( "precondition, three steps of Y+ are three views", ( ydist( held[ 1 ] ) > ydist( held[ 0 ] ) ) && ( ydist( held[ 2 ] ) > ydist( held[ 1 ] ) ) && ( ydist( held[ 3 ] ) > ydist( held[ 2 ] ) ) );
            whole();
        } );
        final int bx = y_plus.getWidth() / 2, by = y_plus.getHeight() / 2;
        post( new MouseEvent( y_plus, MouseEvent.MOUSE_PRESSED, System.currentTimeMillis(), InputEvent.BUTTON1_DOWN_MASK, bx, by, 1, false, MouseEvent.BUTTON1 ) );
        edt( () -> check( "a press alone is no step yet", !TP.smoothMoveUnderWayForTest() && Arrays.equals( state(), held[ 0 ] ) ) );
        for( int i = 0; ( i < 300 ) && !onEdt( () -> TP.heldMoveUnderWay() ); ++i ) {
            Thread.sleep( 10 ); // the button's own timer: its first repeat comes after its initial delay
        }
        edt( () -> {
            check( "held, the button's first repeat starts a chain", TP.heldMoveUnderWay() && Arrays.equals( state(), held[ 0 ] ) );
            check( "the button says it is held down", ( (org.forester.archaeopteryx.util.TypomaticJButton) y_plus ).isHeldDown() );
            frame( TreePanel.SMOOTH_REPEAT_MS / 2 );
            final double mid = ydist( state() );
            // a held step runs at ONE speed: half its time is half its turn (of a factor: the root)
            check( "half the step's time is half the step", Math.abs( mid - Math.sqrt( ydist( held[ 0 ] ) * ydist( held[ 1 ] ) ) ) < ( 0.02 * ydist( held[ 0 ] ) ) );
            y_plus.doClick(); // what the look and feel does when the held button loses the keyboard: one more action
            check( "an action that is no repeat, the button still down, is no step and ends nothing", TP.heldMoveUnderWay() && ( ydist( state() ) == mid ) );
            frame( TreePanel.SMOOTH_REPEAT_MS / 2 );
            check( "at the step's end the chain has begun the next by itself", TP.heldMoveUnderWay() );
            frame( TreePanel.SMOOTH_REPEAT_MS / 2 );
            final double z = ydist( state() );
            check( "which goes on from the first step's end", ( z > ydist( held[ 1 ] ) ) && ( z < ydist( held[ 2 ] ) ) );
        } );
        Thread.sleep( 450 ); // two more of the button's own repeats arrive while the chain runs
        edt( () -> check( "the button's repeats during the chain are the chain's: no step of their own", TP.heldMoveUnderWay() && ( ydist( state() ) < ydist( held[ 2 ] ) ) ) );
        post( new MouseEvent( y_plus, MouseEvent.MOUSE_RELEASED, System.currentTimeMillis(), 0, bx, by, 1, false, MouseEvent.BUTTON1 ) );
        edt( () -> {
            check( "let go: the button is no longer held down", !( (org.forester.archaeopteryx.util.TypomaticJButton) y_plus ).isHeldDown() );
            check( "the step under way goes on", TP.smoothMoveUnderWayForTest() && ( ydist( state() ) < ydist( held[ 2 ] ) ) );
            frame( TreePanel.SMOOTH_REPEAT_MS );
            check( "and is the last: the view rests where two steps end, to the digit", !TP.smoothMoveUnderWayForTest() && Arrays.equals( state(), held[ 2 ] ) );
            whole();
            TP.setSmoothClockForTest( () -> NOW[ 0 ], true );
        } );
        // ---- a notch as the system delivers it: to the WINDOW, which hands it to the tree and then sees it itself ----
        // (the listener that ends a move on other input heard the window's copy of the very notch that started the
        // move, and ended it before its first frame: a wheel that clicks never showed a frame, 2026-12-19)
        edt( () -> {
            whole();
            TP.setSmoothClockForTest( () -> NOW[ 0 ], true );
        } );
        post( windowWheel( -1 ) );
        edt( () -> {
            check( "a notch delivered to the window starts a move that is still under way", TP.smoothMoveUnderWayForTest() );
            frame( 40 );
            check( "and has its frames", TP.smoothMoveUnderWayForTest() && ( TP.smoothFramesForTest() >= 1 ) );
        } );
        post( windowWheel( -1 ) );
        edt( () -> {
            check( "the next notch has a move of its own", TP.smoothMoveUnderWayForTest() );
            TP.finishSmoothMove();
            whole();
        } );
        // ---- the in-between frames of a ROTATION draw their labels as outlines; no other paint does ----
        final int[] texts = new int[ 3 ];
        final int[] ink = new int[ 2 ];
        edt( () -> {
            CP.getLayoutButton( LayoutIcon.Kind.CIRCULAR ).doClick();
            MF._window.validate();
            whole();
            TP.setSmoothClockForTest( () -> NOW[ 0 ], true );
            texts[ 0 ] = TreePanel.turningTextsDrawnForTest();
            picture();
            check( "a paint at rest draws no label as an outline", TreePanel.turningTextsDrawnForTest() == texts[ 0 ] );
        } );
        // ---- a zoom BUTTON's step in a radial layout: 1.25 to the power 0.7 (the diameter grows the tree both ways) ----
        edt( () -> {
            final double d0 = TP.radialDiameter();
            CP.getZoomInYButtonForTest().doClick();
            final double d1 = TP.radialDiameter();
            check( "precondition, a diameter large enough to tell the steps apart (" + d0 + ")", d0 >= 300 );
            check( "Y+ in circular multiplies the diameter by 1.169 (" + ( d1 / d0 ) + ")", Math.abs( ( d1 / d0 ) - 1.169 ) < 0.01 );
            CP.getZoomOutYButtonForTest().doClick();
            check( "and Y- takes it back (" + TP.radialDiameter() + " / " + d0 + ")", Math.abs( TP.radialDiameter() - d0 ) <= 1 );
            whole();
        } );
        post( wheel( InputEvent.SHIFT_DOWN_MASK, -1 ) );
        edt( () -> {
            frame( 40 );
            check( "a rotation is under way", TP.smoothMoveUnderWayForTest() );
            ink[ 0 ] = ink( picture() );
            texts[ 1 ] = TreePanel.turningTextsDrawnForTest();
            check( "its in-between frame draws the labels as outlines (" + ( texts[ 1 ] - texts[ 0 ] ) + ")", ( texts[ 1 ] - texts[ 0 ] ) >= 20 );
            frame( TreePanel.SMOOTH_MS );
            ink[ 1 ] = ink( picture() );
            check( "the frame it ends on does not", !TP.smoothMoveUnderWayForTest() && ( TreePanel.turningTextsDrawnForTest() == texts[ 1 ] ) );
            check( "the outlines are the labels: as much ink in between as at rest (" + ink[ 0 ] + " / " + ink[ 1 ] + ")",
                   ( ink[ 1 ] > 2000 ) && ( Math.abs( ink[ 0 ] - ink[ 1 ] ) * 10 < ink[ 1 ] ) );
            whole();
        } );
        post( wheel( 0, -1 ) );
        edt( () -> {
            frame( 40 );
            check( "a zoom is under way", TP.smoothMoveUnderWayForTest() );
            picture();
            check( "a zoom's in-between frame draws no label as an outline", TreePanel.turningTextsDrawnForTest() == texts[ 1 ] );
            TP.finishSmoothMove();
            whole();
        } );
        // ---- a rotation fits nothing: a layout not fitted since a display setting changed turns as it stands ----
        final BufferedImage[] turned = new BufferedImage[ 1 ];
        final float[] spread = new float[ 2 ];
        edt( () -> {
            CP.getLayoutButton( LayoutIcon.Kind.UNROOTED ).doClick();
            // names long enough for their room to matter to the fit
            for( final org.forester.phylogeny.PhylogenyNode tip : TP.getPhylogeny().getExternalNodes() ) {
                tip.setName( tip.getName() + LONG_NAME );
            }
            CP.displayedPhylogenyMightHaveChanged( true );
            MF._window.validate();
            whole();
            final double angle = TP.getStartingAngle();
            final Runnable names_off = () -> {
                CP.setCheckbox( DisplayOption.SHOW_NODE_NAMES, false );
                CP.displayedPhylogenyMightHaveChanged( true ); // as the checkbox does: measured anew, nothing fitted
                MF._window.validate();
            };
            names_off.run();
            spread[ 0 ] = TP.urtFactorForTest();
            final BufferedImage rest = picture();
            TP.mouseWheelMoved( wheel( InputEvent.SHIFT_DOWN_MASK, -1 ) ); // not the user's: the jump
            turned[ 0 ] = picture();
            check( "unrooted, names off: the jump turns the tree", differing( rest, turned[ 0 ] ) > 0 );
            check( "and leaves its spread alone", TP.urtFactorForTest() == spread[ 0 ] );
            whole();
            check( "precondition, a fit would spread the tree further (" + spread[ 0 ] + " / " + TP.urtFactorForTest() + ")", TP.urtFactorForTest() > spread[ 0 ] );
            CP.setCheckbox( DisplayOption.SHOW_NODE_NAMES, true );
            CP.displayedPhylogenyMightHaveChanged( true );
            TP.setStartingAngle( angle );
            whole();
            names_off.run();
            check( "precondition, the same start again", ( TP.urtFactorForTest() == spread[ 0 ] ) && ( differing( rest, picture() ) == 0 ) );
        } );
        post( wheel( InputEvent.SHIFT_DOWN_MASK, -1 ) );
        edt( () -> {
            check( "the user's turn of it is a move", TP.smoothMoveUnderWayForTest() );
            check( "which starts with the tree as it stood, not fitted anew", TP.urtFactorForTest() == spread[ 0 ] );
            frame( 40 );
            check( "nor is it in between", TP.smoothMoveUnderWayForTest() && ( TP.urtFactorForTest() == spread[ 0 ] ) );
            frame( TreePanel.SMOOTH_MS );
            check( "and it ends on the jump's picture", !TP.smoothMoveUnderWayForTest() && ( differing( turned[ 0 ], picture() ) == 0 ) );
            for( final org.forester.phylogeny.PhylogenyNode tip : TP.getPhylogeny().getExternalNodes() ) {
                tip.setName( tip.getName().substring( 0, tip.getName().length() - LONG_NAME.length() ) );
            }
            CP.setCheckbox( DisplayOption.SHOW_NODE_NAMES, true );
            CP.displayedPhylogenyMightHaveChanged( true );
            whole();
        } );
        // ---- the outlines remembered are bounded by their characters (about 260 bytes each) ----
        edt( () -> {
            final java.awt.image.BufferedImage img = new java.awt.image.BufferedImage( 10, 10, java.awt.image.BufferedImage.TYPE_INT_RGB );
            final java.awt.Graphics2D g = img.createGraphics();
            final java.awt.Font font = new java.awt.Font( "SansSerif", java.awt.Font.PLAIN, 12 );
            final int bound = TreePanel.turningTextMemoryChars();
            check( "the memory of outlines holds 200,000 characters at most", bound == 200000 );
            final java.awt.Shape first = TreePanel.turningTextOutlineForTest( g, font, "bound a" );
            check( "a text asked for again is the remembered outline", TreePanel.turningTextOutlineForTest( g, font, "bound a" ) == first );
            final StringBuilder hundred = new StringBuilder();
            while ( hundred.length() < 92 ) {
                hundred.append( "abcdefgh" );
            }
            int most = 0, starts = 0, before = TreePanel.turningTextCharsRememberedForTest();
            boolean kept = true;
            for( int i = 0; i < ( ( 2 * bound ) / 100 ) + 50; ++i ) {
                final String text = hundred.toString() + ( 10000 + i ); // 101 characters, each text another
                final java.awt.Shape o = TreePanel.turningTextOutlineForTest( g, font, text );
                kept &= ( TreePanel.turningTextOutlineForTest( g, font, text ) == o );
                final int now = TreePanel.turningTextCharsRememberedForTest();
                most = Math.max( most, now );
                if ( now < before ) {
                    ++starts;
                    check( "a full memory starts anew with the text that did not fit", ( now == 101 ) && ( TreePanel.turningTextsRememberedForTest() == 1 ) );
                } else {
                    check( "each text counts its characters", now == ( before + 101 ) );
                }
                before = now;
            }
            check( "never more characters remembered than the bound (" + most + ")", ( most <= bound ) && ( most > ( bound - 101 ) ) );
            check( "the memory started anew two or three times over 400,000 characters (" + starts + ")", ( starts == 2 ) || ( starts == 3 ) );
            check( "a text just drawn is remembered, whenever the memory started anew", kept );
            g.dispose();
        } );
        // ---- zooms and rotations are switched off apart (a rotation's frame can cost ten times a zoom's) ----
        edt( () -> {
            CP.getLayoutButton( LayoutIcon.Kind.CIRCULAR ).doClick();
            MF._window.validate();
            whole();
            TP.setSmoothClockForTest( () -> NOW[ 0 ], true );
        } );
        for( int i = 0; i < slow_frames; ++i ) {
            post( wheel( InputEvent.SHIFT_DOWN_MASK, -1 ) );
            edt( () -> {
                check( "a rotation notch moves", TP.smoothMoveUnderWayForTest() );
                frame( 10 );
                NOW[ 0 ] += slow * 1000000L;
            } );
            edt( () -> {
                NOW[ 0 ] -= slow * 1000000L;
                TP.finishSmoothMove();
            } );
        }
        post( wheel( InputEvent.SHIFT_DOWN_MASK, -1 ) );
        edt( () -> check( "slow rotations: the next rotation jumps", !TP.smoothMoveUnderWayForTest() ) );
        post( wheel( 0, -1 ) );
        edt( () -> {
            check( "but a zoom still moves", TP.smoothMoveUnderWayForTest() );
            TP.finishSmoothMove();
            whole();
            TP.setSmoothClockForTest( () -> NOW[ 0 ], true );
        } );
        // ... and the other way round
        for( int i = 0; i < slow_frames; ++i ) {
            move( slow );
        }
        post( wheel( 0, -1 ) );
        edt( () -> {
            check( "slow zooms: the next zoom jumps", !TP.smoothMoveUnderWayForTest() );
            whole();
        } );
        // ... in THIS layout: another one is judged anew (what a frame costs is a layout's)
        edt( () -> {
            CP.getLayoutButton( LayoutIcon.Kind.ROOT_LEFT ).doClick();
            MF._window.validate();
            whole();
        } );
        post( wheel( 0, -1 ) );
        edt( () -> {
            check( "zooms switched off in circular move in root left", TP.smoothMoveUnderWayForTest() );
            TP.finishSmoothMove();
            CP.getLayoutButton( LayoutIcon.Kind.CIRCULAR ).doClick();
            MF._window.validate();
            whole();
        } );
        for( int i = 0; i < slow_frames; ++i ) {
            move( slow );
        }
        post( wheel( 0, -1 ) );
        edt( () -> {
            check( "back in circular they are judged anew, and switched off again by slow frames", !TP.smoothMoveUnderWayForTest() );
            whole();
        } );
        post( wheel( InputEvent.SHIFT_DOWN_MASK, -1 ) );
        edt( () -> {
            check( "but a rotation still moves", TP.smoothMoveUnderWayForTest() );
            TP.finishSmoothMove();
            whole();
            TP.setSmoothClockForTest( () -> NOW[ 0 ], true );
            CP.getLayoutButton( LayoutIcon.Kind.ROOT_LEFT ).doClick();
            MF._window.validate();
            whole();
        } );
        // ---- a subtree view is a tree of its own: its own tips against the bound, its frames judged anew ----
        final int[] max = new int[ 1 ];
        edt( () -> {
            whole();
            TP.setSmoothClockForTest( () -> NOW[ 0 ], true );
            max[ 0 ] = TP.smoothMaxTipsForTest();
            TP.setSmoothMaxTipsForTest( TP.getPhylogeny().getNumberOfExternalNodes() - 1 );
        } );
        post( wheel( 0, -1 ) );
        edt( () -> {
            check( "the whole tree, over the bound, jumps", !TP.smoothMoveUnderWayForTest() );
            org.forester.phylogeny.PhylogenyNode sub = null;
            for( final org.forester.phylogeny.PhylogenyNode d : TP.getPhylogeny().getRoot().getDescendants() ) {
                if ( d.isInternal() && ( ( sub == null ) || ( d.getNumberOfExternalNodes() > sub.getNumberOfExternalNodes() ) ) ) {
                    sub = d;
                }
            }
            check( "precondition, the root has an internal child", sub != null );
            if ( sub != null ) {
                TP.runNodeMenuEntry( NodeMenuEntry.SUBTREE, sub );
            }
            MF._window.validate();
            check( "precondition, a subtree view of fewer tips, at least 3", TP.isCurrentTreeIsSubtree() && ( TP.getPhylogeny().getNumberOfExternalNodes() >= 3 )
                    && ( TP.getPhylogeny().getNumberOfExternalNodes() <= TP.smoothMaxTipsForTest() ) );
            whole();
        } );
        post( wheel( 0, -1 ) );
        edt( () -> {
            check( "its subtree view, under the bound, moves", TP.smoothMoveUnderWayForTest() );
            TP.finishSmoothMove();
            whole();
        } );
        for( int i = 0; i < slow_frames; ++i ) {
            move( slow );
        }
        post( wheel( 0, -1 ) );
        edt( () -> {
            check( "slow frames switch the view's zooms off", !TP.smoothMoveUnderWayForTest() );
            TP.setSmoothMaxTipsForTest( max[ 0 ] );
            TP.runNodeMenuEntry( NodeMenuEntry.SUBTREE, TP.getPhylogeny().getRoot() );
            MF._window.validate();
            check( "precondition, back in the whole tree", !TP.isCurrentTreeIsSubtree() );
            whole();
        } );
        post( wheel( 0, -1 ) );
        edt( () -> {
            check( "the whole tree is judged anew: it moves", TP.smoothMoveUnderWayForTest() );
            TP.finishSmoothMove();
            whole();
            TP.setSmoothClockForTest( () -> NOW[ 0 ], true );
        } );
        // ---- a move whose tab is no longer in front is dropped, and touches neither tab ----
        post( wheel( 0, -1 ) );
        edt( () -> {
            try {
                AptxUtil.addPhylogeniesToTabs( new Phylogeny[] { Phylogeny.createInstanceFromNhxString( tree( 12 ) ) }, "u", "u", MF.getConfiguration(),
                                               MF.getMainPanel() );
            }
            catch ( final Exception e ) {
                throw new IllegalStateException( e );
            }
            MF._window.validate();
            final TreePanel other = MF.getMainPanel().getCurrentTreePanel();
            check( "precondition, another tab is in front", other != TP );
            final float x = other.getXdistance();
            final float own = TP.getXdistance();
            final int frames = TP.smoothFramesForTest();
            NOW[ 0 ] += 30 * 1000000L;
            TP.smoothFrame();
            check( "a frame of a move whose tab is behind is not taken", ( TP.smoothFramesForTest() == frames ) && ( TP.getXdistance() == own ) && !TP.smoothMoveUnderWayForTest() );
            NOW[ 0 ] += 500 * 1000000L;
            TP.smoothFrame();
            TP.finishSmoothMove();
            check( "a move whose tab is behind is dropped", !TP.smoothMoveUnderWayForTest() && ( other.getXdistance() == x ) );
            check( "and its listener with it", !TP.smoothInputWatchedForTest() );
        } );
        // ---- a radial ZOOM cut short after a frame ends on the jump's picture: putting the end back fits the layout
        // to the end's diameter (not fitted, the bat demo's circle kept the frame's fit: 60,000 pixels differed) ----
        final BufferedImage[] zoomed = new BufferedImage[ 1 ];
        edt( () -> {
            try {
                AptxUtil.addPhylogeniesToTabs( new Phylogeny[] { FigureRenderer.readTrees( new java.io.File( "forester/demo/bat-phylogeny.xml" ) )[ 0 ] }, "bat",
                                               "bat", MF.getConfiguration(), MF.getMainPanel() );
            }
            catch ( final Exception e ) {
                throw new IllegalStateException( e );
            }
            MF._window.validate();
            TP = MF.getMainPanel().getCurrentTreePanel();
            CP = TP.getControlPanel();
            TP.setSmoothClockForTest( () -> NOW[ 0 ], true );
            CP.getLayoutButton( LayoutIcon.Kind.CIRCULAR ).doClick();
            MF._window.validate();
        } );
        for( final int notches : new int[] { -1, -3 } ) {
            edt( () -> {
                whole();
                final BufferedImage rest = picture();
                TP.mouseWheelMoved( wheel( 0, notches ) ); // the jump
                zoomed[ 0 ] = picture();
                check( "the bat tree in a circle, " + notches + " notches: the jump zooms", differing( rest, zoomed[ 0 ] ) > 0 );
                whole();
                check( "precondition, the same start again", differing( rest, picture() ) == 0 );
            } );
            post( wheel( 0, notches ) );
            edt( () -> {
                frame( 30 );
                check( "the zoom is a move, one frame in", TP.smoothMoveUnderWayForTest() );
                picture();
                TP.finishSmoothMove();
                final int d = differing( zoomed[ 0 ], picture() );
                check( notches + " notches cut short show the jump's picture (" + d + " px differ)", d == 0 );
            } );
        }
    }

    // ------------------------------------------------------------------------------------------------------------

    /** A caterpillar with side pairs, branch lengths varied: tall enough to scroll once zoomed in. */
    private static String tree( final int tips ) {
        String t = "(a0:0.1,b0:0.25)";
        for( int i = 1; i < ( tips / 2 ); ++i ) {
            t = "(" + t + ":" + ( 0.05 + ( 0.01 * ( i % 7 ) ) ) + ",(a" + i + ":" + ( 0.1 + ( 0.02 * ( i % 5 ) ) ) + ",b" + i + ":0.2):0.07)";
        }
        return t;
    }

    private static final String LONG_NAME = " a long name of a tip";

    private static void whole() {
        TP.forgetWheelPartsForTest();
        MF.showWhole();
    }

    /** How many frames of {@code ms} each it takes for their running mean, from nought, to pass {@code limit}. */
    private static int framesUntilOff( final int ms, final int limit ) {
        double mean = 0;
        for( int n = 1; n < 1000; ++n ) {
            mean += 0.2 * ( ms - mean ); // (the weight in figures: a test must not restate the constant)
            if ( mean > limit ) {
                return n;
            }
        }
        return -1;
    }

    /** A whole move by a wheel notch whose frames (layout and paint) took {@code took} ms each; then the whole view. */
    private static void move( final int... took ) throws Exception {
        post( wheel( 0, -1 ) );
        for( final int ms : took ) {
            edt( () -> {
                frame( 10 );
                NOW[ 0 ] += ms * 1000000L; // what this frame's layout and paint took
            } );
            edt( () -> NOW[ 0 ] -= ms * 1000000L ); // (its timing has run: the move's own time is not used up by it)
        }
        edt( () -> {
            frame( TreePanel.SMOOTH_MS );
            whole();
        } );
    }

    /** One frame of the move, {@code ms} later. */
    private static void frame( final int ms ) {
        NOW[ 0 ] += ms * 1000000L;
        TP.smoothFrame();
    }

    /** What a zoom or a rotation changes: the scales, the diameter, the angle, where the view is scrolled to. */
    private static double[] state() {
        // settled: a jump leaves the scroll pane to be laid out by the next validation (its scroll bars may still be
        // the ones of the view before), a move has had its frames laid out already
        MF._window.validate();
        return new double[] { TP.getXdistance(), TP.getYdistance(), TP.getXcorrectionFactor(), TP.isRadialLayout() ? TP.radialDiameter() : 0, TP.getStartingAngle(),
                MF.getMainPanel().getCurrentScrollPane().getHorizontalScrollBar().getValue(), MF.getMainPanel().getCurrentScrollPane().getVerticalScrollBar().getValue(),
                TP.getPreferredSize().width, TP.getPreferredSize().height };
    }

    /** Root left: what Y+ and Y- change. */
    private static double ydist( final double[] state ) {
        return state[ 1 ];
    }

    private static double zoom( final double[] state ) {
        return ( state[ 3 ] > 0 ) ? state[ 3 ] : state[ 0 ];
    }

    private static int ink( final BufferedImage img ) {
        int n = 0;
        for( int y = 0; y < img.getHeight(); ++y ) {
            for( int xx = 0; xx < img.getWidth(); ++xx ) {
                final int rgb = img.getRGB( xx, y ), bg = img.getRGB( 0, 0 );
                if ( Math.abs( ( ( rgb >> 8 ) & 255 ) - ( ( bg >> 8 ) & 255 ) ) > 100 ) {
                    ++n;
                }
            }
        }
        return n;
    }

    private static BufferedImage picture() {
        MF._window.validate();
        final Rectangle vr = TP.getVisibleRect();
        final BufferedImage img = new BufferedImage( Math.max( 1, vr.width ), Math.max( 1, vr.height ), BufferedImage.TYPE_INT_RGB );
        final Graphics2D g = img.createGraphics();
        g.translate( -vr.x, -vr.y );
        g.setClip( vr );
        TP.paintComponent( g );
        // twice: the overview's miniature is placed by the box the paint BEFORE drew (so the first paint after a jump
        // still shows it where the old view had it; any later paint, and every move, where it belongs)
        TP.paintComponent( g );
        g.dispose();
        return img;
    }

    private static int differing( final BufferedImage a, final BufferedImage b ) {
        if ( ( a.getWidth() != b.getWidth() ) || ( a.getHeight() != b.getHeight() ) ) {
            return Integer.MAX_VALUE;
        }
        int n = 0;
        for( int y = 0; y < a.getHeight(); ++y ) {
            for( int x = 0; x < a.getWidth(); ++x ) {
                n += ( a.getRGB( x, y ) != b.getRGB( x, y ) ) ? 1 : 0;
            }
        }
        return n;
    }

    private static MouseWheelEvent wheel( final int modifiers, final int notches ) {
        final Rectangle vr = TP.getVisibleRect();
        final int x = vr.x + ( vr.width / 2 ), y = vr.y + ( vr.height / 2 );
        return new MouseWheelEvent( TP, MouseEvent.MOUSE_WHEEL, System.currentTimeMillis(), modifiers, x, y, x, y, 0, false, MouseWheelEvent.WHEEL_UNIT_SCROLL, 1,
                                    notches, notches );
    }

    /** A notch as the system delivers it: an event on the window, over the middle of the tree. */
    private static MouseWheelEvent windowWheel( final int notches ) {
        final Rectangle vr = TP.getVisibleRect();
        final java.awt.Point p = SwingUtilities.convertPoint( TP, vr.x + ( vr.width / 2 ), vr.y + ( vr.height / 2 ), MF._window );
        return new MouseWheelEvent( MF._window, MouseEvent.MOUSE_WHEEL, System.currentTimeMillis(), 0, p.x, p.y, p.x, p.y, 0, false,
                                    MouseWheelEvent.WHEEL_UNIT_SCROLL, 1, notches, notches );
    }

    /** A trackpad's event: no whole notch, a part of one. */
    private static MouseWheelEvent wheelPart( final double part ) {
        final Rectangle vr = TP.getVisibleRect();
        final int x = vr.x + ( vr.width / 2 ), y = vr.y + ( vr.height / 2 );
        return new MouseWheelEvent( TP, MouseEvent.MOUSE_WHEEL, System.currentTimeMillis(), 0, x, y, x, y, 0, false, MouseWheelEvent.WHEEL_UNIT_SCROLL, 1, 0, part );
    }

    /** Posts an event to the event queue, as the system does with the user's, and waits until it is handled. */
    private static void post( final java.awt.AWTEvent event ) throws Exception {
        Toolkit.getDefaultToolkit().getSystemEventQueue().postEvent( event );
        SwingUtilities.invokeAndWait( () -> {
        } );
    }

    /**
     * A key pressed on the tree panel, handled as the user's: dispatched to the panel past the focus manager (which
     * hands a posted key to whichever window has the keyboard -- none, when the test runs behind other programs), so
     * it is the event being handled when the panel's listener runs. On the event thread.
     */
    private static void key( final int code, final char character ) {
        java.awt.KeyboardFocusManager.getCurrentKeyboardFocusManager()
                .redispatchEvent( TP, new KeyEvent( TP, KeyEvent.KEY_PRESSED, System.currentTimeMillis(), 0, code, character ) );
    }

    /** Lets the keyboard focus settle: a move's layouts hand it on and the panel asks for it back, both in later events. */
    private static void pause() throws Exception {
        Thread.sleep( 150 );
        SwingUtilities.invokeAndWait( () -> {
        } );
    }

    /** Whether the tree panel has the keyboard right now; says so, loudly, when not: the check that asked is skipped. */
    private static boolean keyboard( final LayoutIcon.Kind kind ) {
        final boolean has = MF._window.isFocused() && TP.isFocusOwner();
        if ( !has ) {
            System.out.println( "  [SmoothMoveTest] NOT CHECKED (" + kind + "): a check that needs the keyboard -- the tree panel has lost it" );
        }
        return has;
    }

    /** A click of the mouse on a button: pressed and released, each handled as the user's input. */
    private static void press( final Component button ) throws Exception {
        final int x = button.getWidth() / 2, y = button.getHeight() / 2;
        post( new MouseEvent( button, MouseEvent.MOUSE_PRESSED, System.currentTimeMillis(), InputEvent.BUTTON1_DOWN_MASK, x, y, 1, false, MouseEvent.BUTTON1 ) );
        post( new MouseEvent( button, MouseEvent.MOUSE_RELEASED, System.currentTimeMillis(), 0, x, y, 1, false, MouseEvent.BUTTON1 ) );
    }

    private static boolean onEdt( final java.util.function.BooleanSupplier q ) throws Exception {
        final boolean[] answer = { false };
        SwingUtilities.invokeAndWait( () -> answer[ 0 ] = q.getAsBoolean() );
        return answer[ 0 ];
    }

    private static void edt( final Runnable r ) throws Exception {
        final Throwable[] thrown = { null };
        SwingUtilities.invokeAndWait( () -> {
            try {
                r.run();
            }
            catch ( final Throwable t ) {
                thrown[ 0 ] = t;
            }
        } );
        if ( thrown[ 0 ] != null ) {
            thrown[ 0 ].printStackTrace();
            OK[ 0 ] = false;
        }
    }

    private static void check( final String what, final boolean condition ) {
        if ( !condition ) {
            OK[ 0 ] = false;
            System.out.println( "  [SmoothMoveTest] FAILED: " + what );
        }
    }

    private SmoothMoveTest() {
    }
}
