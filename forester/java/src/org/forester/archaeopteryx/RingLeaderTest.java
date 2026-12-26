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

import java.awt.Graphics2D;
import java.awt.GraphicsEnvironment;
import java.awt.image.BufferedImage;
import java.io.File;

import javax.swing.SwingUtilities;

import org.forester.phylogeny.Phylogeny;

/**
 * The circular layout's dotted leaders from a tip to its label on the ring: one where a label has text, none where
 * every label field is off (as in Archaeopteryx.js).
 */
public final class RingLeaderTest {

    public static void main( final String[] args ) {
        final boolean ok = test();
        System.out.println( ok ? "RingLeader: OK." : "RingLeader: FAILED." );
        System.exit( ok ? 0 : 1 );
    }

    public static boolean test() {
        try {
            if ( GraphicsEnvironment.isHeadless() ) {
                return true;
            }
            final Phylogeny phy = FigureRenderer
                    .readTrees( new File( System.getProperty( "user.dir" ), "forester/demo/show-only-matches.xml" ) )[ 0 ];
            final MainFrame[] mf = new MainFrame[ 1 ];
            final boolean[] ok = { true };
            SwingUtilities.invokeAndWait( () -> {
                mf[ 0 ] = MainFrameApplication.createInstance( new Phylogeny[] {}, new Configuration(), "ring leaders" );
                AptxUtil.addPhylogeniesToTabs( new Phylogeny[] { phy }, "ring leaders", "", mf[ 0 ].getConfiguration(),
                                               mf[ 0 ].getMainPanel() );
                mf[ 0 ]._window.setSize( 1300, 850 );
                mf[ 0 ]._window.validate();
                mf[ 0 ].typeChanged( mf[ 0 ]._circular_type_cbmi );
            } );
            try {
                SwingUtilities.invokeAndWait( () -> {
                    final TreePanel tp = mf[ 0 ].getMainPanel().getCurrentTreePanel();
                    final ControlPanel cp = mf[ 0 ].getMainPanel().getControlPanel();
                    paint( tp );
                    // 14 tips at different depths: a leader for every tip that does not reach the ring itself
                    ok[ 0 ] &= ck( tp.labelsDrawnForTest() == 14, "precondition: 14 tip labels drawn, got " + tp.labelsDrawnForTest() );
                    ok[ 0 ] &= ck( tp.ringLeadersDrawnForTest() == 12, "with names on, 12 leaders, got " + tp.ringLeadersDrawnForTest() );
                    for( final DisplayOption o : new DisplayOption[] { DisplayOption.SHOW_NODE_NAMES, DisplayOption.SHOW_TAX_CODE,
                            DisplayOption.SHOW_TAXONOMY_SCIENTIFIC_NAMES, DisplayOption.SHOW_TAXONOMY_COMMON_NAMES,
                            DisplayOption.SHOW_SEQ_NAMES, DisplayOption.SHOW_SEQUENCE_ACC, DisplayOption.SHOW_SEQ_SYMBOLS,
                            DisplayOption.SHOW_GENE_NAMES, DisplayOption.SHOW_PROPERTIES, DisplayOption.SHOW_TAX_RANK } ) {
                        cp.setCheckbox( o, false );
                    }
                    paint( tp );
                    ok[ 0 ] &= ck( tp.labelsDrawnForTest() == 0, "precondition: every label field off, no label drawn, got " + tp.labelsDrawnForTest() );
                    ok[ 0 ] &= ck( tp.ringLeadersDrawnForTest() == 0, "no label, no leader: got " + tp.ringLeadersDrawnForTest() );
                    cp.setCheckbox( DisplayOption.SHOW_NODE_NAMES, true );
                    paint( tp );
                    ok[ 0 ] &= ck( tp.ringLeadersDrawnForTest() == 12, "names on again: 12 leaders again, got " + tp.ringLeadersDrawnForTest() );
                } );
            }
            finally {
                SwingUtilities.invokeAndWait( () -> mf[ 0 ]._window.dispose() );
            }
            return ok[ 0 ];
        }
        catch ( final Throwable e ) {
            e.printStackTrace();
            return false;
        }
    }

    private static boolean ck( final boolean b, final String what ) {
        if ( !b ) {
            System.out.println( "RingLeaderTest FAILED: " + what );
        }
        return b;
    }

    private static void paint( final TreePanel tp ) {
        tp.paintImmediately( 0, 0, tp.getWidth(), tp.getHeight() );
        final BufferedImage img = new BufferedImage( tp.getWidth(), tp.getHeight(), BufferedImage.TYPE_INT_RGB );
        final Graphics2D g = img.createGraphics();
        tp.printAll( g );
        g.dispose();
    }
}
