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
import java.io.File;
import java.util.ArrayList;
import java.util.List;
import java.util.TreeSet;

import javax.swing.JComponent;
import javax.swing.JMenu;
import javax.swing.SwingUtilities;

import org.forester.phylogeny.Phylogeny;
import org.forester.phylogeny.PhylogenyNode;

/**
 * Every tooltip is in sentence case (as in Archaeopteryx.js): its first letter is a capital. Walked, not listed: the
 * window with its menus and the whole control panel (shown or not) in a rectangular, the circular and the unrooted
 * layout, the * Settings window, the node menu of a tip, of an inner node and of the root, and the clock plot's window.
 */
public final class TooltipSentenceCaseTest {

    /** Too few tooltips walked means the walk broke, and then the rule was never asked. */
    private static final int LEAST_WALKED = 150;

    public static void main( final String[] args ) {
        final boolean ok = test();
        System.out.println( ok ? "TooltipSentenceCase: OK." : "TooltipSentenceCase: FAILED." );
        System.exit( ok ? 0 : 1 );
    }

    public static boolean test() {
        try {
            boolean ok = true;
            ok &= ck( !startsWell( "zoom in" ), "the rule must refuse \"zoom in\"" );
            ok &= ck( !startsWell( "<html><b>zoom</b> in</html>" ), "the rule must look past markup" );
            ok &= ck( startsWell( "Zoom in" ) && startsWell( "<html>Zoom</html>" ) && startsWell( "3 tips" )
                    && startsWell( "\"A\" is shown" ) && startsWell( "" ), "the rule must take a capital, a digit, a quote" );
            if ( GraphicsEnvironment.isHeadless() ) {
                return ok;
            }
            final TreeSet<String> all = new TreeSet<>();
            for( final String demo : new String[] { "show-only-matches.xml", "domain-architectures.xml", "branch-events.xml",
                    "genome-regions.xml", "best-clock-root.xml" } ) {
                final Phylogeny phy = FigureRenderer
                        .readTrees( new File( System.getProperty( "user.dir" ), "forester/demo/" + demo ) )[ 0 ];
                final MainFrame[] mf = new MainFrame[ 1 ];
                SwingUtilities.invokeAndWait( () -> {
                    mf[ 0 ] = MainFrameApplication.createInstance( new Phylogeny[] {}, new Configuration(), "tooltips" );
                    AptxUtil.addPhylogeniesToTabs( new Phylogeny[] { phy }, "tooltips", "", mf[ 0 ].getConfiguration(),
                                                   mf[ 0 ].getMainPanel() );
                    mf[ 0 ]._window.setSize( 1200, 800 );
                    mf[ 0 ]._window.validate();
                } );
                try {
                    SwingUtilities.invokeAndWait( () -> {
                        final TreePanel tp = mf[ 0 ].getMainPanel().getCurrentTreePanel();
                        walk( mf[ 0 ]._window, all );
                        nodeMenus( tp, all );
                        mf[ 0 ].typeChanged( mf[ 0 ]._circular_type_cbmi );
                        walk( mf[ 0 ]._window, all );
                        nodeMenus( tp, all );
                        mf[ 0 ].typeChanged( mf[ 0 ]._unrooted_type_cbmi );
                        walk( mf[ 0 ]._window, all );
                        nodeMenus( tp, all );
                        final SettingsDialog settings = new SettingsDialog( mf[ 0 ] );
                        walk( settings, all );
                        settings.dispose();
                        final ClockPlotWindow plot = new ClockPlotWindow( mf[ 0 ] );
                        walk( plot, all );
                        plot.dispose();
                    } );
                }
                finally {
                    SwingUtilities.invokeAndWait( () -> mf[ 0 ]._window.dispose() );
                }
            }
            ok &= ck( all.size() >= LEAST_WALKED, "precondition: at least " + LEAST_WALKED + " different tooltips walked, got " + all.size() );
            final List<String> bad = new ArrayList<>();
            for( final String tip : all ) {
                if ( !startsWell( tip ) ) {
                    bad.add( tip );
                }
            }
            for( final String tip : bad ) {
                System.out.println( "TooltipSentenceCaseTest: not in sentence case: " + ( tip.length() > 110 ? tip.substring( 0, 110 ) : tip ) );
            }
            ok &= ck( bad.isEmpty(), bad.size() + " of " + all.size() + " tooltips do not start with a capital" );
            return ok;
        }
        catch ( final Throwable e ) {
            e.printStackTrace();
            return false;
        }
    }

    /** The first character that is not markup is not a lower-case letter. */
    static boolean startsWell( final String tip ) {
        final String text = tip.replaceAll( "<[^>]*>", "" ).trim();
        return text.isEmpty() || !Character.isLowerCase( text.charAt( 0 ) );
    }

    private static void nodeMenus( final TreePanel tp, final TreeSet<String> out ) {
        final Phylogeny phy = tp.getPhylogeny();
        final PhylogenyNode tip = phy.getFirstExternalNode();
        for( final PhylogenyNode n : new PhylogenyNode[] { tip, tip.getParent(), phy.getRoot() } ) {
            if ( n != null ) {
                walk( tp.buildNodeMenu( n ), out );
            }
        }
    }

    private static void walk( final Component c, final TreeSet<String> out ) {
        if ( c instanceof JComponent ) {
            final String tip = ( ( JComponent ) c ).getToolTipText();
            if ( ( tip != null ) && !tip.isEmpty() ) {
                out.add( tip );
            }
        }
        if ( c instanceof JMenu ) {
            for( final Component child : ( ( JMenu ) c ).getMenuComponents() ) {
                walk( child, out );
            }
        }
        if ( c instanceof Container ) {
            for( final Component child : ( ( Container ) c ).getComponents() ) {
                walk( child, out );
            }
        }
    }

    private static boolean ck( final boolean b, final String what ) {
        if ( !b ) {
            System.out.println( "TooltipSentenceCaseTest FAILED: " + what );
        }
        return b;
    }
}
