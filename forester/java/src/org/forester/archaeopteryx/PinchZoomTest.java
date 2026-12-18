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
import java.lang.reflect.InvocationHandler;
import java.lang.reflect.Method;

import javax.swing.SwingUtilities;

import org.forester.phylogeny.Phylogeny;

/**
 * Pinch to zoom ({@link PinchZoom}, {@link TreePanel#zoomByPinch}; Christian, 2026-12-18), in root left, circular and
 * unrooted: a pinch of 8 percent is a wheel notch; a hundred pinches of a thousandth each add up (a radial diameter is
 * whole pixels); fingers together zoom out and undo it; a pinch is capped; a pinch of nothing, or of no number, zooms
 * nothing. What Apple's gesture interface calls -- {@code magnify(event)} -- is driven through the listener's own
 * handler with an event of the same shape, since a test cannot pinch; an event that cannot be read zooms nothing.
 * Installing never throws, here and where the JVM does not export Apple's package. Headful; a green no-op headless.
 */
public final class PinchZoomTest {

    /** The shape of Apple's {@code MagnificationEvent}: one getter. */
    public static final class Pinch {

        private final double _by;

        Pinch( final double by ) {
            _by = by;
        }

        public double getMagnification() {
            return _by;
        }
    }

    public interface Magnifies {

        void magnify( Object event );
    }

    public static void main( final String[] args ) {
        final boolean ok = test();
        System.out.println( "PinchZoom: " + ( ok ? "OK." : "FAILED." ) );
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
                mf[ 0 ] = MainFrameApplication.createInstance( new Phylogeny[] {}, new Configuration(), "pinch zoom" );
                mf[ 0 ]._window.setSize( 900, 700 );
                AptxUtil.addPhylogeniesToTabs( new Phylogeny[] { phy }, "t", "t", mf[ 0 ].getConfiguration(), mf[ 0 ].getMainPanel() );
            } );
            TestWindows.settle( mf[ 0 ]._window, 900, 700 );
            SwingUtilities.invokeAndWait( () -> {
                try {
                    run( mf[ 0 ], ok );
                }
                catch ( final Throwable e ) {
                    e.printStackTrace();
                    ok[ 0 ] = false;
                }
            } );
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

    private static void run( final MainFrame mf, final boolean[] ok ) throws Throwable {
        final TreePanel tp = mf.getMainPanel().getCurrentTreePanel();
        final ControlPanel cp = tp.getControlPanel();
        final InvocationHandler listener = PinchZoom.handler( tp );
        final Method magnify = Magnifies.class.getMethod( "magnify", Object.class );
        // installing a second time must not throw either, whatever this JVM exports
        final boolean installed = PinchZoom.install( tp );
        check( ok, "what the panel says of its listener is what installing says: " + installed, installed == tp.pinchZoomInstalledForTest() );
        for( final LayoutIcon.Kind kind : new LayoutIcon.Kind[] { LayoutIcon.Kind.ROOT_LEFT, LayoutIcon.Kind.CIRCULAR, LayoutIcon.Kind.UNROOTED } ) {
            final boolean radial = kind != LayoutIcon.Kind.ROOT_LEFT;
            final String at = kind + ": ";
            cp.getLayoutButton( kind ).doClick();
            mf._window.validate();
            mf.showWhole();
            final double x0 = zoom( tp, radial );
            final float y0 = tp.getYdistance();
            // a wheel notch, for comparison: the calls the wheel makes
            cp.zoomInX( AptxConstants.WHEEL_ZOOM_IN_FACTOR, AptxConstants.WHEEL_ZOOM_IN_X_CORRECTION_FACTOR );
            if ( !radial ) {
                cp.zoomInY( AptxConstants.WHEEL_ZOOM_IN_FACTOR );
            }
            cp.displayedViewChanged();
            final double notch = zoom( tp, radial ) / x0;
            final double y_notch = tp.getYdistance() / y0;
            check( ok, at + "precondition, a notch zooms in by several percent, got " + notch, notch > 1.04 );
            // ---- a pinch of the notch's own percentage is a notch ----
            mf.showWhole();
            check( ok, at + "precondition, the whole view is back", zoom( tp, radial ) == x0 );
            listener.invoke( null, magnify, new Object[] { new Pinch( AptxConstants.WHEEL_ZOOM_IN_FACTOR - 1.0 ) } );
            check( ok, at + "a pinch of 8 percent is a wheel notch, got " + ( zoom( tp, radial ) / x0 ) + " for " + notch,
                   Math.abs( ( zoom( tp, radial ) / x0 ) - notch ) < 0.004 );
            if ( !radial ) {
                check( ok, at + "both axes follow, got " + ( tp.getYdistance() / y0 ) + " for " + y_notch, Math.abs( ( tp.getYdistance() / y0 ) - y_notch ) < 0.004 );
            }
            // ---- a hundred pinches of a thousandth each: every one counts ----
            mf.showWhole();
            for( int i = 0; i < 100; ++i ) {
                tp.zoomByPinch( 0.001 );
            }
            final double want = Math.pow( Math.pow( notch, 1 / ( Math.log( AptxConstants.WHEEL_ZOOM_IN_FACTOR ) ) ), Math.log( 1.001 ) * 100 );
            check( ok, at + "a hundred pinches of a thousandth zoom in by a tenth, got " + ( zoom( tp, radial ) / x0 ) + " for " + want,
                   ( ( zoom( tp, radial ) / x0 ) > 1.05 ) && ( Math.abs( ( zoom( tp, radial ) / x0 ) - want ) < 0.01 ) );
            // ... and the fingers together again undo it
            for( int i = 0; i < 100; ++i ) {
                tp.zoomByPinch( ( 1 / 1.001 ) - 1 );
            }
            check( ok, at + "fingers together undo it, got " + ( zoom( tp, radial ) / x0 ), Math.abs( ( zoom( tp, radial ) / x0 ) - 1 ) < 0.006 );
            // ---- fingers together from the whole view: out ----
            tp.zoomByPinch( -0.05 );
            check( ok, at + "fingers together zoom out, got " + ( zoom( tp, radial ) / x0 ), ( zoom( tp, radial ) / x0 ) < 0.98 );
            // ---- capped, and nothing for nothing ----
            mf.showWhole();
            tp.zoomByPinch( 40 );
            final double capped = zoom( tp, radial ) / x0;
            mf.showWhole();
            tp.zoomByPinch( TreePanel.MAX_PINCH );
            check( ok, at + "a wild pinch is capped at the largest one, got " + capped + " for " + ( zoom( tp, radial ) / x0 ),
                   ( capped > 1.2 ) && ( capped < 2.0 ) && ( capped == ( zoom( tp, radial ) / x0 ) ) );
            mf.showWhole();
            tp.zoomByPinch( 0 );
            tp.zoomByPinch( Double.NaN );
            tp.zoomByPinch( Double.POSITIVE_INFINITY );
            listener.invoke( null, magnify, new Object[] { "not an event" } );
            listener.invoke( null, magnify, new Object[] { null } );
            listener.invoke( null, magnify, null );
            check( ok, at + "a pinch of nothing, of no number, or one that cannot be read zooms nothing, got " + ( zoom( tp, radial ) / x0 ),
                   ( zoom( tp, radial ) == x0 ) && ( tp.getYdistance() == y0 ) );
        }
        // ---- the listener is an object like any other to the interface that holds it ----
        final Object proxy = java.lang.reflect.Proxy.newProxyInstance( PinchZoomTest.class.getClassLoader(), new Class<?>[] { Magnifies.class }, listener );
        check( ok, "the listener equals itself, hashes and has a name", proxy.equals( proxy ) && !proxy.equals( "x" ) && ( proxy.hashCode() == System.identityHashCode( proxy ) )
                && "PinchZoom listener".equals( proxy.toString() ) );
        mf.showWhole();
        final double before = tp.getXdistance();
        ( (Magnifies) proxy ).magnify( new Pinch( 0.05 ) );
        check( ok, "a pinch through the interface zooms", tp.getXdistance() != before || tp.isRadialLayout() );
    }

    private static double zoom( final TreePanel tp, final boolean radial ) {
        return radial ? tp.radialDiameter() : tp.getXdistance();
    }

    private static void check( final boolean[] ok, final String what, final boolean condition ) {
        if ( !condition ) {
            ok[ 0 ] = false;
            System.out.println( "  [PinchZoomTest] FAILED: " + what );
        }
    }

    private PinchZoomTest() {
    }
}
