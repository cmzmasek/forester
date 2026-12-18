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

import java.lang.reflect.InvocationHandler;
import java.lang.reflect.Proxy;

import javax.swing.JComponent;

import org.forester.util.ForesterUtil;

/**
 * Pinch to zoom on a Mac trackpad (Christian, 2026-12-18). macOS does not send a pinch as a wheel event: Java hears
 * of it only through Apple's own gesture interface ({@code com.apple.eawt.event}), reached here by reflection, as
 * {@link FullScreen} reaches the native full screen -- and like it only where the JVM exports the package
 * ({@code --add-exports java.desktop/com.apple.eawt.event=ALL-UNNAMED}: the installed program and the jar's manifest
 * do). Without it, and on every other system, nothing is installed and nothing is said. Elsewhere a pinch arrives as
 * Ctrl + wheel, which zooms as the plain wheel does.
 * <p>
 * A pinch event carries the part the fingers moved since the last one (0.01 = one percent further apart); the tree
 * zooms by that factor, through the same step as the wheel ({@link TreePanel#zoomByPinch}).
 */
final class PinchZoom {

    /** Listens for pinches over {@code tp}. False where that cannot be done (not a Mac, the package not exported). */
    static boolean install( final TreePanel tp ) {
        if ( !ForesterUtil.isMac() ) {
            return false;
        }
        try {
            final Class<?> listener = Class.forName( "com.apple.eawt.event.MagnificationListener" );
            Class.forName( "com.apple.eawt.event.GestureUtilities" )
                    .getMethod( "addGestureListenerTo", JComponent.class, Class.forName( "com.apple.eawt.event.GestureListener" ) )
                    .invoke( null, tp, Proxy.newProxyInstance( PinchZoom.class.getClassLoader(), new Class<?>[] { listener }, handler( tp ) ) );
            return true;
        }
        catch ( final Throwable e ) {
            return false; // not exported (run from an IDE), or a JDK without it: no pinch, as before
        }
    }

    /** What the gesture interface calls: {@code magnify(event)} zooms by the event's {@code getMagnification()}. */
    static InvocationHandler handler( final TreePanel tp ) {
        return ( proxy, method, args ) -> {
            switch ( method.getName() ) {
                case "magnify":
                    if ( ( args != null ) && ( args.length == 1 ) && ( args[ 0 ] != null ) ) {
                        try {
                            final Object by = args[ 0 ].getClass().getMethod( "getMagnification" ).invoke( args[ 0 ] );
                            if ( by instanceof Number ) {
                                tp.zoomByPinch( ( (Number) by ).doubleValue() );
                            }
                        }
                        catch ( final ReflectiveOperationException e ) {
                            // an event that cannot be read zooms nothing
                        }
                    }
                    return null;
                case "equals":
                    return proxy == args[ 0 ];
                case "hashCode":
                    return System.identityHashCode( proxy );
                case "toString":
                    return "PinchZoom listener";
                default:
                    return null;
            }
        };
    }

    private PinchZoom() {
    }
}
