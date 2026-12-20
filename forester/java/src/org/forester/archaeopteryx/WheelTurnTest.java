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

import java.awt.GraphicsEnvironment;
import java.awt.Rectangle;
import java.awt.event.InputEvent;
import java.awt.event.MouseEvent;
import java.awt.event.MouseWheelEvent;

import javax.swing.SwingUtilities;

import org.forester.phylogeny.Phylogeny;

/**
 * A wheel turned by PART of a notch zooms or rotates by that part (Christian, 2026-12-18): a trackpad or a freely
 * turning wheel reports fractions ({@code getPreciseWheelRotation}) many times a second, and the whole-notch count
 * Java derives from them -- 0 for most events -- made such a device zoom in jumps. Checked in root left, circular and
 * unrooted: a whole notch is what it always was, to the digit (the same calls the handler made before); a quarter
 * notch is the notch's factor to the power 1/4, also when the whole-notch count of the event is 0; four quarters are a
 * notch; a quarter back undoes a quarter; two and a half notches are two and a half; Shift zooms one axis in a
 * rectangular layout and rotates a radial one, by the part; a wild value is capped. Headful; a green no-op headless.
 */
public final class WheelTurnTest {

    public static void main( final String[] args ) {
        final boolean ok = test();
        System.out.println( "WheelTurn: " + ( ok ? "OK." : "FAILED." ) );
        System.exit( ok ? 0 : 1 );
    }

    public static boolean test() {
        if ( GraphicsEnvironment.isHeadless() ) {
            return true;
        }
        final boolean[] ok = { true };
        final MainFrame[] mf = new MainFrame[ 1 ];
        try {
            final Phylogeny phy = Phylogeny
                    .createInstanceFromNhxString( "(((alpha:0.1,beta:0.2):0.1,(gamma:0.3,delta:0.1):0.2):0.1,((epsilon:0.2,zeta:0.1):0.3,(eta:0.2,(theta:0.1,iota:0.4):0.1):0.1):0.2)" );
            SwingUtilities.invokeAndWait( () -> {
                mf[ 0 ] = MainFrameApplication.createInstance( new Phylogeny[] {}, new Configuration(), "wheel turn" );
                mf[ 0 ]._window.setSize( 900, 700 );
                AptxUtil.addPhylogeniesToTabs( new Phylogeny[] { phy }, "t", "t", mf[ 0 ].getConfiguration(), mf[ 0 ].getMainPanel() );
            } );
            TestWindows.settle( mf[ 0 ]._window, 900, 700 );
            SwingUtilities.invokeAndWait( () -> run( mf[ 0 ], ok ) );
        }
        catch ( final Throwable e ) {
            e.printStackTrace();
            ok[ 0 ] = false;
        }
        finally {
            try {
                SwingUtilities.invokeAndWait( () -> {
                    if ( mf[ 0 ] != null ) {
                        mf[ 0 ].dispose();
                    }
                } );
            }
            catch ( final Exception e ) {
                // closing only
            }
        }
        return ok[ 0 ];
    }

    private static void run( final MainFrame mf, final boolean[] ok ) {
        final TreePanel tp = mf.getMainPanel().getCurrentTreePanel();
        final ControlPanel cp = tp.getControlPanel();
        // ---- the turn an event stands for ----
        // WHICH device: a wheel that clicks reports whole notches with every event, and on a Mac a "precise" turn of
        // a tenth for a slow click -- it is taken by its notches. A turn of NO whole notch is a trackpad's: it, and
        // what follows within a second, is taken by its parts.
        tp.forgetWheelPartsForTest();
        check( ok, "a whole notch is a turn of 1", tp.wheelTurn( wheel( tp, 0, -1, -1.0 ) ) == -1.0 );
        check( ok, "a clicking wheel's slow click (a tenth, one notch) is a notch", tp.wheelTurn( wheel( tp, 0, -1, -0.1 ) ) == -1.0 );
        check( ok, "and its fast turn (2.3, two notches) is two", tp.wheelTurn( wheel( tp, 0, 2, 2.3 ) ) == 2.0 );
        check( ok, "a turn of no whole notch is taken by its part", tp.wheelTurn( wheel( tp, 0, 0, 0.25 ) ) == 0.25 );
        check( ok, "and so is what follows it, whole-notch count or not", tp.wheelTurn( wheel( tp, 0, -1, -0.1 ) ) == -0.1 );
        check( ok, "a wild turn is capped at " + TreePanel.MAX_WHEEL_TURN, ( tp.wheelTurn( wheel( tp, 0, 500, 500.0 ) ) == 10 )
                && ( tp.wheelTurn( wheel( tp, 0, -500, -500.0 ) ) == -10 ) );
        check( ok, "a turn that is no number falls back on the whole notches", tp.wheelTurn( wheel( tp, 0, 2, Double.NaN ) ) == 2 );
        tp.forgetWheelPartsForTest();
        check( ok, "once the trackpad is forgotten a slow click is a notch again", tp.wheelTurn( wheel( tp, 0, 1, 0.1 ) ) == 1.0 );
        check( ok, "a free-spinning wheel's notches are capped too, got " + tp.wheelTurn( wheel( tp, 0, 500, 500.0 ) ),
               ( tp.wheelTurn( wheel( tp, 0, 500, 500.0 ) ) == 10 ) && ( tp.wheelTurn( wheel( tp, 0, -40, -39.6 ) ) == -10 ) );
        // the second after a trackpad is kept open by the trackpad only: a wheel that clicks within it is taken by its
        // parts, but its clicks do not renew it
        final long[] now = { 5000000000L };
        tp.setSmoothClockForTest( () -> now[ 0 ], false );
        check( ok, "a trackpad's part", tp.wheelTurn( wheel( tp, 0, 0, 0.25 ) ) == 0.25 );
        now[ 0 ] += 600 * 1000000L;
        check( ok, "a click 0.6 s after the trackpad is taken by its part", tp.wheelTurn( wheel( tp, 0, 1, 0.1 ) ) == 0.1 );
        now[ 0 ] += 600 * 1000000L;
        check( ok, "a click 1.2 s after the trackpad (0.6 s after the last click) is a notch: clicks do not keep the second open, got "
                + tp.wheelTurn( wheel( tp, 0, 1, 0.1 ) ), tp.wheelTurn( wheel( tp, 0, 1, 0.1 ) ) == 1.0 );
        check( ok, "a trackpad's part opens it again", ( tp.wheelTurn( wheel( tp, 0, 0, 0.25 ) ) == 0.25 ) && ( tp.wheelTurn( wheel( tp, 0, 1, 0.1 ) ) == 0.1 ) );
        now[ 0 ] += TreePanel.WHEEL_PARTS_MS * 1000000L;
        check( ok, "exactly a second later still by part", tp.wheelTurn( wheel( tp, 0, 1, 0.1 ) ) == 0.1 );
        now[ 0 ] += 1000000L;
        check( ok, "a millisecond more: a notch", tp.wheelTurn( wheel( tp, 0, 1, 0.1 ) ) == 1.0 );
        tp.setSmoothClockForTest( null, false );
        tp.forgetWheelPartsForTest();
        // ... through the handler too: a slow click of a clicking wheel zooms a whole notch, as it always did
        mf.showWhole();
        final float click0 = tp.getXdistance();
        tp.mouseWheelMoved( wheel( tp, 0, -1, -0.1 ) );
        check( ok, "a slow click zooms a whole notch, got " + ( tp.getXdistance() / click0 ), ( tp.getXdistance() / click0 ) > 1.04 );
        mf.showWhole();
        check( ok, "a whole notch's factor is the notch's own, to the digit",
               ( TreePanel.wheelFactor( AptxConstants.WHEEL_ZOOM_IN_FACTOR, 1 ) == AptxConstants.WHEEL_ZOOM_IN_FACTOR )
                       && ( TreePanel.wheelFactor( AptxConstants.WHEEL_ZOOM_OUT_X_CORRECTION_FACTOR, 1 ) == AptxConstants.WHEEL_ZOOM_OUT_X_CORRECTION_FACTOR ) );
        for( final LayoutIcon.Kind kind : new LayoutIcon.Kind[] { LayoutIcon.Kind.ROOT_LEFT, LayoutIcon.Kind.CIRCULAR, LayoutIcon.Kind.UNROOTED } ) {
            final boolean radial = kind != LayoutIcon.Kind.ROOT_LEFT;
            final String at = kind + ": ";
            cp.getLayoutButton( kind ).doClick();
            mf._window.validate();
            // ---- a whole notch: the calls the handler always made ----
            mf.showWhole();
            final double x0 = zoom( tp, radial ); final float y0 = tp.getYdistance();
            cp.zoomInX( AptxConstants.WHEEL_ZOOM_IN_FACTOR, AptxConstants.WHEEL_ZOOM_IN_X_CORRECTION_FACTOR );
            if ( !radial ) {
                cp.zoomInY( AptxConstants.WHEEL_ZOOM_IN_FACTOR );
            }
            cp.displayedViewChanged();
            final double x_calls = zoom( tp, radial ); final float y_calls = tp.getYdistance();
            mf.showWhole();
            check( ok, at + "precondition, the whole view is where it was: " + zoom( tp, radial ) + " / " + x0, ( zoom( tp, radial ) == x0 ) && ( tp.getYdistance() == y0 ) );
            tp.mouseWheelMoved( wheel( tp, 0, -1, -1.0 ) );
            final double x1 = zoom( tp, radial ); final float y1 = tp.getYdistance();
            check( ok, at + "a whole notch zooms as ever, to the digit: " + x1 + " / " + x_calls + ", " + y1 + " / " + y_calls, ( x1 == x_calls ) && ( y1 == y_calls ) );
            final double notch = x1 / x0;
            check( ok, at + "precondition, a notch zooms in by several percent, got " + notch, notch > 1.04 );
            // ---- a quarter notch, whole-notch count 0 (what a trackpad sends) ----
            mf.showWhole();
            final double c0 = tp.getXcorrectionFactor();
            tp.mouseWheelMoved( wheel( tp, 0, 0, -0.25 ) );
            if ( !radial ) {
                // the depth axis's correction factor has a notch factor of its own, and takes the same part of it
                final double want = Math.pow( AptxConstants.WHEEL_ZOOM_IN_X_CORRECTION_FACTOR, 0.25 );
                check( ok, at + "the depth correction takes a quarter of ITS notch, got " + ( tp.getXcorrectionFactor() / c0 ) + " for " + want,
                       Math.abs( ( tp.getXcorrectionFactor() / c0 ) - want ) < 0.002 );
            }
            final double quarter = zoom( tp, radial ) / x0;
            check( ok, at + "a quarter notch zooms by the notch's fourth root, got " + quarter + " for " + Math.pow( notch, 0.25 ),
                   ( quarter > 1.005 ) && ( Math.abs( quarter - Math.pow( notch, 0.25 ) ) < ( radial ? 0.008 : 0.004 ) ) );
            if ( !radial ) {
                check( ok, at + "both axes follow, got " + ( tp.getYdistance() / y0 ), Math.abs( ( tp.getYdistance() / y0 ) - Math.pow( y1 / y0, 0.25 ) ) < ( radial ? 0.008 : 0.004 ) );
            }
            // ... a quarter back undoes it
            tp.mouseWheelMoved( wheel( tp, 0, 0, 0.25 ) );
            check( ok, at + "a quarter back undoes a quarter, got " + ( zoom( tp, radial ) / x0 ), Math.abs( ( zoom( tp, radial ) / x0 ) - 1 ) < ( radial ? 0.008 : 0.004 ) );
            // ... four quarters are a notch
            mf.showWhole();
            for( int i = 0; i < 4; ++i ) {
                tp.mouseWheelMoved( wheel( tp, 0, ( i == 3 ) ? -1 : 0, -0.25 ) );
            }
            check( ok, at + "four quarters are a notch, got " + ( zoom( tp, radial ) / x0 ) + " for " + notch, Math.abs( ( zoom( tp, radial ) / x0 ) - notch ) < 0.006 );
            // ... and so are a hundred hundredths, the size a trackpad sends: each must COUNT (a radial diameter is whole
            // pixels, and a thousandth more of 600 px rounded to nothing, every time)
            mf.showWhole();
            for( int i = 0; i < 100; ++i ) {
                tp.mouseWheelMoved( wheel( tp, 0, 0, -0.01 ) );
            }
            check( ok, at + "a hundred hundredths are a notch, got " + ( zoom( tp, radial ) / x0 ) + " for " + notch, Math.abs( ( zoom( tp, radial ) / x0 ) - notch ) < 0.006 );
            for( int i = 0; i < 100; ++i ) {
                tp.mouseWheelMoved( wheel( tp, 0, 0, 0.01 ) );
            }
            check( ok, at + "and a hundred back are where it started, got " + ( zoom( tp, radial ) / x0 ), Math.abs( ( zoom( tp, radial ) / x0 ) - 1 ) < 0.004 );
            // ... and two and a half notches in one event are two and a half
            mf.showWhole();
            tp.mouseWheelMoved( wheel( tp, 0, -2, -2.5 ) );
            check( ok, at + "two and a half notches, got " + ( zoom( tp, radial ) / x0 ) + " for " + Math.pow( notch, 2.5 ),
                   Math.abs( ( zoom( tp, radial ) / x0 ) - Math.pow( notch, 2.5 ) ) < 0.02 );
            // ... and three whole notches in one event are three notches one by one, to the digit
            mf.showWhole();
            for( int i = 0; i < 3; ++i ) {
                tp.mouseWheelMoved( wheel( tp, 0, -1, -1.0 ) );
            }
            final double x3 = zoom( tp, radial );
            final float y3 = tp.getYdistance();
            mf.showWhole();
            tp.mouseWheelMoved( wheel( tp, 0, -3, -3.0 ) );
            check( ok, at + "three notches at once are three notches, got " + zoom( tp, radial ) + " / " + x3, ( zoom( tp, radial ) == x3 ) && ( tp.getYdistance() == y3 ) );
            // ---- Shift: one axis in a rectangular layout, a rotation in a radial one ----
            mf.showWhole();
            if ( radial ) {
                final double a0 = tp.getStartingAngle();
                tp.rotateRadial( true );
                final double step = tp.getStartingAngle() - a0;
                tp.rotateRadial( false );
                check( ok, at + "precondition, a rotation step turns the tree and back: " + step, ( step > 0.01 ) && ( Math.abs( tp.getStartingAngle() - a0 ) < 1e-9 ) );
                tp.mouseWheelMoved( wheel( tp, InputEvent.SHIFT_DOWN_MASK, -1, -1.0 ) );
                check( ok, at + "Shift + a whole notch is one rotation step, got " + ( tp.getStartingAngle() - a0 ), Math.abs( ( tp.getStartingAngle() - a0 ) - step ) < 1e-12 );
                tp.mouseWheelMoved( wheel( tp, InputEvent.SHIFT_DOWN_MASK, 0, -0.5 ) );
                check( ok, at + "Shift + half a notch is half a step more, got " + ( tp.getStartingAngle() - a0 ), Math.abs( ( tp.getStartingAngle() - a0 ) - ( 1.5 * step ) ) < 1e-9 );
                tp.mouseWheelMoved( wheel( tp, InputEvent.SHIFT_DOWN_MASK, 1, 1.5 ) );
                check( ok, at + "and one and a half back is where it started, got " + ( tp.getStartingAngle() - a0 ), Math.abs( tp.getStartingAngle() - a0 ) < 1e-9 );
                check( ok, at + "a rotation leaves the zoom alone", zoom( tp, radial ) == x0 );
            }
            else {
                tp.mouseWheelMoved( wheel( tp, InputEvent.SHIFT_DOWN_MASK, 0, -0.5 ) );
                check( ok, at + "Shift + half a notch zooms the rows only, got " + ( tp.getYdistance() / y0 ) + " and " + ( zoom( tp, radial ) / x0 ),
                       ( ( tp.getYdistance() / y0 ) > 1.01 ) && ( Math.abs( ( tp.getYdistance() / y0 ) - Math.sqrt( y1 / y0 ) ) < 0.006 ) && ( zoom( tp, radial ) == x0 ) );
                mf.showWhole();
                tp.mouseWheelMoved( wheel( tp, InputEvent.SHIFT_DOWN_MASK | InputEvent.ALT_DOWN_MASK, 0, -0.5 ) );
                check( ok, at + "Shift + Alt + half a notch zooms the depth only, got " + ( zoom( tp, radial ) / x0 ) + " and " + ( tp.getYdistance() / y0 ),
                       ( ( zoom( tp, radial ) / x0 ) > 1.01 ) && ( tp.getYdistance() == y0 ) );
            }
            // ---- an event that turned nothing changes nothing ----
            mf.showWhole();
            tp.mouseWheelMoved( wheel( tp, 0, 0, 0.0 ) );
            check( ok, at + "no turn, no zoom", ( zoom( tp, radial ) == x0 ) && ( tp.getYdistance() == y0 ) );
        }
    }

    /** How far in the view is zoomed: the depth scale of a rectangular layout, the diameter (whole px) of a radial one. */
    private static double zoom( final TreePanel tp, final boolean radial ) {
        return radial ? tp.radialDiameter() : tp.getXdistance();
    }

    /** A wheel event at the middle of the view: the whole-notch count and the precise turn, as a device reports both. */
    private static MouseWheelEvent wheel( final TreePanel tp, final int modifiers, final int notches, final double precise ) {
        final Rectangle vr = tp.getVisibleRect();
        final int x = vr.x + ( vr.width / 2 ), y = vr.y + ( vr.height / 2 );
        return new MouseWheelEvent( tp, MouseEvent.MOUSE_WHEEL, System.currentTimeMillis(), modifiers, x, y, x, y, 0, false,
                                    MouseWheelEvent.WHEEL_UNIT_SCROLL, 1, notches, precise );
    }

    private static void check( final boolean[] ok, final String what, final boolean condition ) {
        if ( !condition ) {
            ok[ 0 ] = false;
            System.out.println( "  [WheelTurnTest] FAILED: " + what );
        }
    }

    private WheelTurnTest() {
    }
}
