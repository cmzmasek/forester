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

import java.awt.Color;
import java.awt.GraphicsEnvironment;
import java.awt.Rectangle;
import java.awt.image.BufferedImage;
import java.io.File;

import javax.swing.SwingUtilities;

import org.forester.phylogeny.Phylogeny;
import org.forester.phylogeny.PhylogenyNode;
import org.forester.phylogeny.data.Taxonomy;

/**
 * ONE legend where two would say the same ({@code TreePanel.rankLegendRepeatsColorBy}, Christian, 2026-12-13, "merge
 * into one"): the rank legend is not drawn where it only repeats the Color-by legend -- the same taxa, each in the same
 * colour with the same count. The clade-boxes-with-brackets demo opens coloured by genus with genus boxes, and keyed
 * both with two identical 13-row legends.
 * <ul>
 * <li>as the demo opens: one legend, the Color-by legend; the rank legend leaves no hit region behind;</li>
 * <li>a Color-by colour of one's own (a row recoloured) is worn by the genus box too: still one legend;</li>
 * <li>coloured by FAMILY instead: the two say different things -- both drawn;</li>
 * <li>a focused annotation column's legend in the shared slot: the rank legend is the clades' key -- drawn;</li>
 * <li>Color by off: the rank legend is the only key -- drawn;</li>
 * <li>Colorize Subtrees by genus, then Color by genus: the same genera in other colours -- both drawn;</li>
 * <li>a tip without its genus field, placed by its parent's genus: the same genera and colours, other counts -- both
 * drawn.</li>
 * </ul>
 * Painted as the window paints (the legends record where they are drawn only on screen).
 */
public final class LegendRepeatTest {

    public static void main( final String[] args ) {
        final boolean ok = test();
        System.out.println( "LegendRepeat: " + ( ok ? "OK." : "FAILED." ) );
        System.exit( ok ? 0 : 1 );
    }

    public static boolean test() {
        if ( GraphicsEnvironment.isHeadless() ) {
            return true;
        }
        final boolean[] ok = { true };
        try {
            final Phylogeny phy = FigureRenderer.readTrees( new File( System.getProperty( "user.dir" ),
                                                                      "forester/demo/clade-boxes-with-brackets.xml" ) )[ 0 ];
            final boolean was = MainFrame.isRenderingOnly();
            SwingUtilities.invokeAndWait( () -> {
                MainFrame mf = null;
                try {
                    MainFrame.setRenderingOnly( true ); // no load-time dialogs
                    mf = MainFrameApplication.createInstance( new Phylogeny[] { phy }, new Configuration() );
                    mf._window.setLocation( -32000, -32000 );
                    mf._window.setVisible( true );
                    final TreePanel tp = mf.getMainPanel().getCurrentTreePanel();
                    mf.getMainPanel().getControlPanel().showWhole();
                    // AS THE DEMO OPENS
                    if ( !"ncbi:genus".equals( tp.getColorByPropertyRef() ) || !tp.hasRankLegend()
                            || !"Taxonomy: genus".equals( tp.rankLegendTitleForTest() ) ) {
                        fail( ok, "precondition: the demo opens coloured by ncbi:genus with a genus rank legend (Color by "
                                + tp.getColorByPropertyRef() + ", " + tp.rankLegendTitleForTest() + ")" );
                    }
                    oneLegend( ok, "as the demo opens", tp );
                    // A COLOUR OF ONE'S OWN: the genus box wears the Color-by colour, so the one legend still keys both
                    // (an override is keyed by the value's group key, as a click on the row sets it: "panthera")
                    final String key = tp.getPropertyColorScheme().getValueKeys().get( "Panthera" );
                    final Color own = new Color( 0x12, 0x34, 0x56 );
                    tp.setColorOverride( key, own );
                    if ( !own.equals( tp.getPropertyColorScheme().getValueColors().get( "Panthera" ) ) ) {
                        fail( ok, "precondition: Panthera recoloured in the Color-by legend (key " + key + "), got "
                                + tp.getPropertyColorScheme().getValueColors().get( "Panthera" ) );
                    }
                    if ( !own.equals( tp.rankLegendColor( "Panthera" ) ) ) {
                        fail( ok, "a Panthera of one's own in the Color-by legend: the genus box should wear it, got "
                                + tp.rankLegendColor( "Panthera" ) );
                    }
                    oneLegend( ok, "a Panthera of one's own", tp );
                    tp.clearColorOverride( key );
                    // A FOCUSED ANNOTATION COLUMN holds the shared slot: the Color-by legend is not drawn, so the rank
                    // legend is the clades' key and stays
                    tp.setAnnotationColumns( java.util.Collections.singletonList(
                            new AnnotationColumns.ColumnSpec( "ncbi:family", AnnotationColumns.Type.COLOR_STRIP ) ) );
                    tp.setFocusedAnnotationColumn( 0 );
                    paint( tp );
                    if ( tp.focusedAnnotationColumnForTest() != 0 ) {
                        fail( ok, "precondition: the family column's legend shown" );
                    }
                    if ( tp.rankLegendRepeatsColorByForTest() || ( tp.getRankLegendBoundsForTest() == null ) ) {
                        fail( ok, "a focused annotation column: the rank legend is the clades' key and is drawn (repeats "
                                + tp.rankLegendRepeatsColorByForTest() + ", " + tp.getRankLegendBoundsForTest() + ")" );
                    }
                    tp.setAnnotationColumns( new java.util.ArrayList<>() );
                    oneLegend( ok, "the column gone again", tp );
                    // COLOURED BY FAMILY: the two legends say different things
                    tp.setColorByPropertyRef( "ncbi:family" );
                    twoLegends( ok, "coloured by family", tp );
                    // COLOR BY OFF: the rank legend is the only key
                    tp.setColorByPropertyRef( null );
                    paint( tp );
                    if ( tp.rankLegendRepeatsColorByForTest() || ( tp.getRankLegendBoundsForTest() == null ) ) {
                        fail( ok, "Color by off: the rank legend is the only key and is drawn (repeats "
                                + tp.rankLegendRepeatsColorByForTest() + ", " + tp.getRankLegendBoundsForTest() + ")" );
                    }
                    // and back: one legend again
                    tp.setColorByPropertyRef( "ncbi:genus" );
                    oneLegend( ok, "coloured by genus again", tp );
                    // COLORIZE SUBTREES by genus deals the rank palette's colours, which a later Color by does not
                    // repaint: the same genera in other colours -- two legends
                    tp.setColorByPropertyRef( null );
                    if ( tp.colorByRank( "genus", TaxonSource.TREE ) < 1 ) {
                        fail( ok, "precondition: Colorize Subtrees by genus colours clades" );
                    }
                    tp.setColorByPropertyRef( "ncbi:genus" );
                    final Color dot = tp.getPropertyColorScheme().getValueColors().get( "Panthera" );
                    if ( ( dot == null ) || dot.equals( tp.rankLegendColor( "Panthera" ) ) ) {
                        fail( ok, "precondition: after Colorize Subtrees, Panthera in two colours (Color by " + dot
                                + ", colorized " + tp.rankLegendColor( "Panthera" ) + ")" );
                    }
                    twoLegends( ok, "colorized by genus, then coloured by genus", tp );
                }
                catch ( final Throwable t ) {
                    t.printStackTrace();
                    ok[ 0 ] = TestFail.here();
                }
                finally {
                    MainFrame.setRenderingOnly( was );
                    if ( mf != null ) {
                        mf.dispose();
                    }
                }
            } );
        }
        catch ( final Throwable e ) {
            e.printStackTrace();
            return false;
        }
        // THE COUNTS: Panthera leo loses its ncbi:genus, and its parent names the genus -- the clade rule places the tip
        // by that ancestor (the joint rule), Color by finds no value on it: the same genera in the same colours, but
        // Panthera 4 tips in one legend and 3 in the other -- two legends
        try {
            final Phylogeny phy = FigureRenderer.readTrees( new File( System.getProperty( "user.dir" ),
                                                                      "forester/demo/clade-boxes-with-brackets.xml" ) )[ 0 ];
            final PhylogenyNode leo = phy.getNode( "Panthera leo" );
            leo.getNodeData().getProperties().getProperties().removeIf( pr -> "ncbi:genus".equals( pr.getRef() ) );
            final Taxonomy genus = new Taxonomy();
            genus.setScientificName( "Panthera" );
            genus.setRank( "genus" );
            leo.getParent().getNodeData().setTaxonomy( genus );
            if ( !leo.getNodeData().getProperties().getPropertiesWithGivenRef( "ncbi:genus" ).isEmpty() ) {
                fail( ok, "fixture: Panthera leo's ncbi:genus removed" );
            }
            withTree( phy, ok, tp -> {
                tp.setColorByPropertyRef( "ncbi:genus" ); // (with a tip short of a genus, auto-colour picks another field)
                final Integer by_rank = tp.rankLegendCount( "Panthera" );
                final Integer by_color = tp.getPropertyColorScheme().getValueCounts().get( "Panthera" );
                if ( ( by_rank == null ) || ( by_color == null ) || by_rank.equals( by_color ) ) {
                    fail( ok, "precondition: Panthera counted differently by the clade rule (" + by_rank
                            + ") and by Color by (" + by_color + ")" );
                }
                twoLegends( ok, "a tip placed by its ancestor's genus", tp );
            } );
        }
        catch ( final Throwable e ) {
            e.printStackTrace();
            return false;
        }
        return ok[ 0 ];
    }

    private interface Body {

        void run( TreePanel tp ) throws Exception;
    }

    /** Opens {@code phy} as the window opens a tree, off screen, and runs {@code body} on the EDT. */
    private static void withTree( final Phylogeny phy, final boolean[] ok, final Body body ) throws Exception {
        final boolean was = MainFrame.isRenderingOnly();
        SwingUtilities.invokeAndWait( () -> {
            MainFrame mf = null;
            try {
                MainFrame.setRenderingOnly( true );
                mf = MainFrameApplication.createInstance( new Phylogeny[] { phy }, new Configuration() );
                mf._window.setLocation( -32000, -32000 );
                mf._window.setVisible( true );
                mf.getMainPanel().getControlPanel().showWhole();
                body.run( mf.getMainPanel().getCurrentTreePanel() );
            }
            catch ( final Throwable t ) {
                t.printStackTrace();
                ok[ 0 ] = TestFail.here();
            }
            finally {
                MainFrame.setRenderingOnly( was );
                if ( mf != null ) {
                    mf.dispose();
                }
            }
        } );
    }

    private static void oneLegend( final boolean[] ok, final String what, final TreePanel tp ) {
        paint( tp );
        if ( !tp.rankLegendRepeatsColorByForTest() ) {
            fail( ok, what + ": the rank legend repeats the Color-by legend" );
        }
        if ( tp.getPropertyLegendBounds() == null ) {
            fail( ok, what + ": the Color-by legend is drawn" );
        }
        if ( tp.getRankLegendBoundsForTest() != null ) {
            fail( ok, what + ": the repeating rank legend is not drawn, got " + tp.getRankLegendBoundsForTest() );
        }
    }

    private static void twoLegends( final boolean[] ok, final String what, final TreePanel tp ) {
        paint( tp );
        final Rectangle shared = tp.getPropertyLegendBounds();
        final Rectangle rank = tp.getRankLegendBoundsForTest();
        if ( tp.rankLegendRepeatsColorByForTest() || ( shared == null ) || ( rank == null ) ) {
            fail( ok, what + ": both legends drawn (repeats " + tp.rankLegendRepeatsColorByForTest() + ", " + shared
                    + ", " + rank + ")" );
        }
    }

    /** A paint as the window paints, read in this same EDT step. */
    private static void paint( final TreePanel tp ) {
        tp.validate();
        tp.printAll( new BufferedImage( Math.max( 100, tp.getWidth() ), Math.max( 100, tp.getHeight() ),
                                        BufferedImage.TYPE_INT_RGB ).getGraphics() );
    }

    private static void fail( final boolean[] ok, final String message ) {
        System.out.println( "  [LegendRepeatTest] " + message );
        ok[ 0 ] = false;
    }
}
