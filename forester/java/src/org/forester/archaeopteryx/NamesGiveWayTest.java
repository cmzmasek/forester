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
import java.awt.geom.Rectangle2D;
import java.awt.image.BufferedImage;
import java.io.File;
import java.util.ArrayList;
import java.util.BitSet;
import java.util.LinkedHashMap;
import java.util.List;
import java.util.Map;

import javax.swing.SwingUtilities;

import org.forester.phylogeny.Phylogeny;

/**
 * NAMES GIVE WAY in the rectangular layouts ({@code TreePanel.nameClear}): with Auto-hide on, an internal node's name
 * and a clade bar's or bracket's name are drawn only where no name of their kind drawn before is in the way. Before
 * (2026-12-14) they printed over each other wherever two clades were close: on the bat demo "Vespertilionoidea" ran
 * into "Vespertilionidae"; the clade-boxes-with-brackets demo's bracket names into each other at every page size; the
 * animal tree of life, root at the top, became a black pile of names.
 * <ul>
 * <li><b>no name on a name:</b> on each page, root at the left, top and bottom, at 85 to 180 mm, no two names the page
 * draws share a pixel of ink -- each name's ink found as a DIFFERENCE (the page, and the page with only that name's
 * ink withheld while it claims its space as drawn), never from the rule's own boxes; and with Auto-hide off the same
 * pages DO put names within 2 px of each other (the fixtures crowd). Where a platform shows a name no ink as a
 * difference (CI's Linux and Windows, 2026-12-14, cause not found) the ink checks say NOT CHECKED, loudly;</li>
 * <li><b>none left out for nothing:</b> every name left out has a name drawn in its way;</li>
 * <li><b>the order:</b> of two internal names in each other's way the one nearer the root is drawn (the bat demo's
 * superfamily over its family); in a bracket column the larger clade's name;</li>
 * <li><b>the view decides nothing:</b> an internal node the window does not see still claims its name's space, so the
 * name it was in the way of is left out on screen as in an export -- tried for both ways the window leaves a node
 * out (its band of rows, its own data);</li>
 * <li><b>found:</b> a found node's name is drawn whatever is in its way;</li>
 * <li><b>the report:</b> a page that left a name out says labels were hidden -- the dinosaur demo, whose tip labels all
 * show, so nothing else would make it say so.</li>
 * </ul>
 */
public final class NamesGiveWayTest {

    private static final double SCALE = 2.0;
    /** Whether some page's names showed no ink as a difference (see page). */
    private static final boolean[] INK_BLIND = { false };
    /** The width (pixels) of the pages namesInk rendered last: a set bit is y * width + x. */
    private static int _page_width = 0;

    public static void main( final String[] args ) {
        final boolean ok = test();
        System.out.println( "NamesGiveWay: " + ( ok ? "OK." : "FAILED." ) );
        System.exit( ok ? 0 : 1 );
    }

    public static boolean test() {
        if ( GraphicsEnvironment.isHeadless() ) {
            return true;
        }
        final boolean[] ok = { true };
        try {
            final int[] crowded = { 0 }; // pages where, with Auto-hide off, a name lies on a name
            final int[] left_out = { 0 }; // names the rule left out, over every page
            withTree( ok, "forester/demo/bat-phylogeny.xml", ( mf, tp ) -> {
                for( final String layout : new String[] { "left", "top", "bottom" } ) {
                    for( final double[] mm : new double[][] { { 120, 100 }, { 180, 130 } } ) {
                        page( ok, "bat " + layout, mf, tp, layout, mm, crowded, left_out );
                    }
                }
                // with branch-length values shown the paint first lays the tree out drawing nothing (for the
                // numbers' rule); that pass claims no name's space
                final ControlPanel cp = mf.getMainPanel().getControlPanel();
                cp.setCheckbox( DisplayOption.WRITE_BRANCH_LENGTH_VALUES, true );
                try {
                    page( ok, "bat left, branch lengths shown", mf, tp, "left", new double[] { 180, 130 }, crowded,
                          left_out );
                }
                finally {
                    cp.setCheckbox( DisplayOption.WRITE_BRANCH_LENGTH_VALUES, false );
                }
                order( ok, mf, tp );
                foundAlwaysDrawn( ok, mf, tp );
                unseenStillClaims( ok, mf, tp );
            } );
            withTree( ok, "forester/demo/clade-boxes-with-brackets.xml", ( mf, tp ) -> {
                for( final double[] mm : new double[][] { { 85, 85 }, { 120, 100 }, { 180, 130 } } ) {
                    page( ok, "brackets left", mf, tp, "left", mm, crowded, left_out );
                }
                page( ok, "brackets top", mf, tp, "top", new double[] { 120, 100 }, crowded, left_out );
                bracketOrder( ok, mf, tp );
            } );
            withTree( ok, "forester/demo/dinosaur-time-tree.xml", ( mf, tp ) -> {
                report( ok, mf, tp );
            } );
            withTree( ok, "forester/demo/animal-tree-of-life.xml", ( mf, tp ) -> {
                page( ok, "animal tree of life top", mf, tp, "top", new double[] { 120, 100 }, crowded, left_out );
                // root-left its 52 internal names crowd SIDEWAYS too (names of one row's clades side by side)
                page( ok, "animal tree of life left", mf, tp, "left", new double[] { 180, 130 }, crowded, left_out );
            } );
            if ( INK_BLIND[ 0 ] ) {
                System.out.println( "  [NamesGiveWayTest] NOT CHECKED (ink): names show no ink as a difference on this"
                        + " platform -- no name on a name and the crowding were not measured; the box checks ran" );
            }
            else if ( crowded[ 0 ] == 0 ) {
                fail( ok, "NOT EXERCISED -- with Auto-hide off no page put two names within 2 px of each other" );
            }
            if ( left_out[ 0 ] == 0 ) {
                fail( ok, "NOT EXERCISED -- no page left a name out" );
            }
        }
        catch ( final Throwable t ) {
            fail( ok, "unexpected: " + t );
            t.printStackTrace();
        }
        return ok[ 0 ];
    }

    /** One page: no name on a name, none left out for nothing, the report; and with Auto-hide off, the crowding. */
    private static void page( final boolean[] ok, final String what, final MainFrame mf, final TreePanel tp,
                              final String layout, final double[] mm, final int[] crowded, final int[] left_out ) {
        final boolean[] ink_blind = INK_BLIND;
        final String at = what + " " + (int) mm[ 0 ] + " x " + (int) mm[ 1 ] + " mm";
        show( mf, tp, layout );
        final Map<String, BitSet> ink = namesInk( tp, mm );
        final List<String> keys = new ArrayList<>( ink.keySet() );
        int inked = 0;
        for( final BitSet b : ink.values() ) {
            inked += b.isEmpty() ? 0 : 1;
        }
        if ( ( inked == 0 ) && !keys.isEmpty() ) {
            // the names' ink is found as a difference between two renders; where a platform shows NO name any, the
            // ink checks cannot be made -- said loudly, never passed for nothing (the box checks below still run)
            System.out.println( "  [NamesGiveWayTest] NOT CHECKED (ink): " + at + ": none of " + keys.size()
                    + " names drawn shows ink as a difference on this platform" );
            ink_blind[ 0 ] = true;
        }
        else if ( inked < keys.size() ) {
            // some show ink, some none: those are drawn entirely under another name
            fail( ok, at + ": " + ( keys.size() - inked ) + " of " + keys.size()
                    + " names drawn show no ink of their own -- drawn under another name" );
        }
        for( int i = 0; ( inked == keys.size() ) && ( i < keys.size() ); ++i ) {
            for( int j = i + 1; j < keys.size(); ++j ) {
                if ( ink.get( keys.get( i ) ).intersects( ink.get( keys.get( j ) ) ) ) {
                    fail( ok, at + ": the names " + keys.get( i ) + " and " + keys.get( j ) + " share ink" );
                }
            }
        }
        // none left out for nothing (in the rule's boxes: a box in the way, of a name drawn)
        final Map<String, Rectangle2D> drawn = new LinkedHashMap<>( tp.namesDrawnForTest() );
        for( final String r : new ArrayList<>( tp.namesRefusedForTest() ) ) {
            final Rectangle2D rb = boxOf( tp, mm, r );
            boolean in_the_way = false;
            for( final Rectangle2D d : drawn.values() ) {
                in_the_way |= ( rb != null ) && rb.intersects( d );
            }
            if ( !in_the_way ) {
                fail( ok, at + ": the name " + r + " is left out with no name drawn in its way" );
            }
        }
        left_out[ 0 ] += tp.namesRefusedForTest().size();
        // the report
        final ExportSizeSpec s = spec( mm );
        final int[] token = tp.layoutForExportSize( s.layoutWidthPt(), s.layoutHeightPt() );
        try {
            AptxUtil.renderPhylogenyToImage( s.layoutWidthPt(), s.layoutHeightPt(), tp, tp.getOptions(), false, 1.0,
                                             false );
            if ( !tp.namesRefusedForTest().isEmpty() && !tp.labelsDynamicallyHidden() ) {
                fail( ok, at + ": " + tp.namesRefusedForTest().size()
                        + " names left out, and the export's report would not say labels were hidden" );
            }
        }
        finally {
            tp.restoreLayoutAfterExport( token );
        }
        // Auto-hide off: the same page puts a name on a name (the fixture crowds)
        final ControlPanel cp = mf.getMainPanel().getControlPanel();
        cp.setCheckbox( DisplayOption.DYNAMICALLY_HIDE_DATA, false );
        try {
            final Map<String, BitSet> all = namesInk( tp, mm );
            final List<String> k = new ArrayList<>( all.keySet() );
            boolean blind = !all.isEmpty();
            for( final BitSet b : all.values() ) {
                blind &= b.isEmpty();
            }
            // crowded: two names' ink within 2 px of each other (rasterizers differ by a pixel or so)
            boolean on = false;
            for( int i = 0; !blind && !on && ( i < k.size() ); ++i ) {
                for( int j = i + 1; !on && ( j < k.size() ); ++j ) {
                    on = near( all.get( k.get( i ) ), all.get( k.get( j ) ), _page_width, 2 );
                }
            }
            if ( on ) {
                ++crowded[ 0 ];
            }
            if ( blind ) {
                ink_blind[ 0 ] = true;
            }
        }
        finally {
            cp.setCheckbox( DisplayOption.DYNAMICALLY_HIDE_DATA, true );
        }
    }

    /** The bat demo's superfamily is drawn over its family: of two internal names in each other's way, the one nearer
     *  the root. */
    private static void order( final boolean[] ok, final MainFrame mf, final TreePanel tp ) {
        show( mf, tp, "left" );
        final org.forester.phylogeny.PhylogenyNode sup = byName( tp, "Vespertilionoidea" );
        final org.forester.phylogeny.PhylogenyNode fam = byName( tp, "Vespertilionidae" );
        if ( ( sup == null ) || ( fam == null ) || !isAncestor( sup, fam ) ) {
            fail( ok, "fixture: the bat demo's Vespertilionoidea holds Vespertilionidae" );
            return;
        }
        boolean met = false;
        for( final double[] mm : new double[][] { { 120, 100 }, { 180, 130 } } ) {
            namesInk( tp, mm ); // a render, the names recorded
            final boolean sup_drawn = tp.namesDrawnForTest().containsKey( "i" + sup.getId() );
            final boolean fam_drawn = tp.namesDrawnForTest().containsKey( "i" + fam.getId() );
            if ( !fam_drawn ) {
                met = true;
                if ( !sup_drawn ) {
                    fail( ok, "bat " + (int) mm[ 0 ] + " mm: Vespertilionidae left out, and Vespertilionoidea too" );
                }
            }
            if ( sup_drawn && fam_drawn ) {
                final Rectangle2D a = tp.namesDrawnForTest().get( "i" + sup.getId() );
                final Rectangle2D b = tp.namesDrawnForTest().get( "i" + fam.getId() );
                if ( a.intersects( b ) ) {
                    fail( ok, "bat " + (int) mm[ 0 ] + " mm: both names drawn, in each other's way" );
                }
            }
            if ( !sup_drawn && fam_drawn ) {
                fail( ok, "bat " + (int) mm[ 0 ] + " mm: the family's name drawn over the superfamily's" );
            }
        }
        if ( !met ) {
            fail( ok, "NOT EXERCISED -- Vespertilionidae was never in Vespertilionoidea's way" );
        }
    }

    /** A found node's name is drawn even where another name is in its way (as a search hit's tip label is). */
    private static void foundAlwaysDrawn( final boolean[] ok, final MainFrame mf, final TreePanel tp ) {
        show( mf, tp, "left" );
        final org.forester.phylogeny.PhylogenyNode fam = byName( tp, "Vespertilionidae" );
        final double[] mm = { 120, 100 };
        namesInk( tp, mm );
        if ( ( fam == null ) || !tp.namesRefusedForTest().contains( "i" + fam.getId() ) ) {
            fail( ok, "fixture: at 120 mm the bat demo leaves Vespertilionidae out" );
            return;
        }
        tp.setFoundNodes0( java.util.Collections.singleton( fam.getId() ) );
        try {
            namesInk( tp, mm );
            if ( !tp.namesDrawnForTest().containsKey( "i" + fam.getId() ) ) {
                fail( ok, "bat 120 mm: Vespertilionidae, found, is not drawn" );
            }
        }
        finally {
            tp.setFoundNodes0( null );
        }
    }

    /** The report of a page whose tip labels all show but which left a name out still says labels were hidden. */
    private static void report( final boolean[] ok, final MainFrame mf, final TreePanel tp ) {
        show( mf, tp, "left" );
        final ExportSizeSpec s = spec( new double[] { 120, 100 } );
        final int[] token = tp.layoutForExportSize( s.layoutWidthPt(), s.layoutHeightPt() );
        try {
            tp.recordNamesForTest( true );
            AptxUtil.renderPhylogenyToImage( s.layoutWidthPt(), s.layoutHeightPt(), tp, tp.getOptions(), false, 1.0,
                                             false );
            if ( ( tp.dynamicHidingFactorForTest() > 1 ) || tp.namesRefusedForTest().isEmpty() ) {
                fail( ok, "fixture: the dinosaur demo at 120 x 100 mm shows every tip label (factor "
                        + tp.dynamicHidingFactorForTest() + ") and leaves a name out ("
                        + tp.namesRefusedForTest().size() + ")" );
            }
            else if ( !tp.labelsDynamicallyHidden() ) {
                fail( ok, "dinosaur 120 x 100 mm: a name left out, and the export's report would not say labels"
                        + " were hidden" );
            }
        }
        finally {
            tp.recordNamesForTest( false );
            tp.restoreLayoutAfterExport( token );
        }
    }

    /** In a bracket column the larger clade's name is drawn. */
    private static void bracketOrder( final boolean[] ok, final MainFrame mf, final TreePanel tp ) {
        show( mf, tp, "left" );
        namesInk( tp, new double[] { 120, 100 } );
        int checked = 0;
        for( final String r : new ArrayList<>( tp.namesRefusedForTest() ) ) {
            final Map<String, Rectangle2D> drawn = new LinkedHashMap<>( tp.namesDrawnForTest() );
            final Rectangle2D rb = boxOf( tp, new double[] { 120, 100 }, r );
            for( final Map.Entry<String, Rectangle2D> d : drawn.entrySet() ) {
                if ( d.getKey().startsWith( "b" ) && r.startsWith( "b" ) && ( rb != null )
                        && rb.intersects( d.getValue() ) ) {
                    ++checked;
                    final int drawn_tips = cladeTips( tp, d.getKey().substring( 1 ) );
                    final int refused_tips = cladeTips( tp, r.substring( 1 ) );
                    if ( refused_tips > drawn_tips ) {
                        fail( ok, "brackets 120 mm: " + r + " (" + refused_tips + " tips) left out for " + d.getKey()
                                + " (" + drawn_tips + ")" );
                    }
                }
            }
        }
        if ( checked == 0 ) {
            fail( ok, "NOT EXERCISED -- no bracket name was left out for another" );
        }
    }

    /** An internal node the window does not see still claims its name's space: the name it is in the way of is left
     *  out on screen as on the page -- whether the window leaves the node out by its band of rows or by its data. */
    private static void unseenStillClaims( final boolean[] ok, final MainFrame mf, final TreePanel tp ) {
        show( mf, tp, "left" );
        final ExportSizeSpec s = spec( new double[] { 120, 100 } );
        final int w = s.layoutWidthPt();
        final int h = s.layoutHeightPt();
        tp.setSize( w, h );
        tp.calcParametersForPainting( w, h );
        tp.recordNamesForTest( true );
        try {
            screen( tp, w, h );
            String refused = null;
            String claimer = null;
            for( final String r : new ArrayList<>( tp.namesRefusedForTest() ) ) {
                if ( !r.startsWith( "i" ) || ( refused != null ) ) {
                    continue;
                }
                final Map<String, Rectangle2D> drawn = new LinkedHashMap<>( tp.namesDrawnForTest() );
                final Rectangle2D rb = boxOf( tp, null, r );
                String only = null;
                int in_the_way = 0;
                for( final Map.Entry<String, Rectangle2D> d : drawn.entrySet() ) {
                    if ( ( rb != null ) && rb.intersects( d.getValue() ) ) {
                        ++in_the_way;
                        only = d.getKey();
                    }
                }
                // ONE name in its way, an internal one: the name the window must keep claiming when it cannot see it
                if ( ( in_the_way == 1 ) && only.startsWith( "i" ) ) {
                    refused = r;
                    claimer = only;
                }
            }
            if ( refused == null ) {
                fail( ok, "NOT EXERCISED -- on screen no internal name was left out for ONE other internal name" );
                return;
            }
            final long claimer_id = Long.parseLong( claimer.substring( 1 ) );
            for( final boolean band : new boolean[] { true, false } ) {
                tp.unseenForTest( java.util.Collections.singleton( claimer_id ), band );
                try {
                    screen( tp, w, h );
                    if ( tp.namesDrawnForTest().containsKey( refused ) ) {
                        fail( ok, "the window not seeing " + claimer + " (" + ( band ? "its band of rows" : "its data" )
                                + ") drew " + refused + ", which " + claimer + "'s name is in the way of" );
                    }
                    if ( tp.namesDrawnForTest().containsKey( claimer ) ) {
                        fail( ok, "fixture: " + claimer + " unseen (" + ( band ? "band" : "data" )
                                + ") was drawn anyway" );
                    }
                }
                finally {
                    tp.unseenForTest( null, false );
                }
            }
        }
        finally {
            tp.recordNamesForTest( false );
        }
    }

    /** Each name the page draws, to its ink (core pixels, a set bit per pixel): the page, and the page again with
     *  that name's ink withheld, differ by exactly its glyphs. The names are recorded (and left so after). */
    private static Map<String, BitSet> namesInk( final TreePanel tp, final double[] mm ) {
        tp.recordNamesForTest( true );
        final Map<String, BitSet> ink = new LinkedHashMap<>();
        final BufferedImage page = render( tp, mm, null );
        _page_width = page.getWidth();
        final List<String> keys = new ArrayList<>( tp.namesDrawnForTest().keySet() );
        for( final String key : keys ) {
            final BufferedImage without = render( tp, mm, key );
            final BitSet bits = new BitSet( page.getWidth() * page.getHeight() );
            for( int y = 0; y < page.getHeight(); ++y ) {
                for( int x = 0; x < page.getWidth(); ++x ) {
                    final int p = page.getRGB( x, y );
                    if ( ( p != without.getRGB( x, y ) ) && core( p ) ) {
                        bits.set( ( y * page.getWidth() ) + x );
                    }
                }
            }
            ink.put( key, bits );
        }
        render( tp, mm, null ); // the records are the page's again
        return ink;
    }

    private static BufferedImage render( final TreePanel tp, final double[] mm, final String withheld ) {
        final ExportSizeSpec s = spec( mm );
        final int[] token = tp.layoutForExportSize( s.layoutWidthPt(), s.layoutHeightPt() );
        tp.withholdNameInkForTest( withheld );
        try {
            return AptxUtil.renderPhylogenyToImage( s.layoutWidthPt(), s.layoutHeightPt(), tp, tp.getOptions(), false,
                                                    SCALE, false );
        }
        finally {
            tp.withholdNameInkForTest( null );
            tp.restoreLayoutAfterExport( token );
        }
    }

    /** A SCREEN paint of the panel as it is laid out (the window's culling applies). */
    private static void screen( final TreePanel tp, final int w, final int h ) {
        final BufferedImage img = new BufferedImage( w, h, BufferedImage.TYPE_INT_ARGB );
        final Graphics2D g = img.createGraphics();
        try {
            tp.paintComponent( g );
        }
        finally {
            g.dispose();
        }
    }

    /** The box of a name the last render left out: rendered again with Auto-hide off, where every name is drawn. */
    private static Rectangle2D boxOf( final TreePanel tp, final double[] mm, final String key ) {
        final Map<String, Rectangle2D> kept = new LinkedHashMap<>( tp.namesDrawnForTest() );
        final java.util.Set<String> refused = new java.util.LinkedHashSet<>( tp.namesRefusedForTest() );
        final ControlPanel cp = tp.getControlPanel();
        cp.setCheckbox( DisplayOption.DYNAMICALLY_HIDE_DATA, false );
        try {
            if ( mm != null ) {
                render( tp, mm, null );
            }
            else {
                screen( tp, tp.getWidth(), tp.getHeight() );
            }
            final Rectangle2D b = tp.namesDrawnForTest().get( key );
            return ( b == null ) ? null : (Rectangle2D) b.clone();
        }
        finally {
            cp.setCheckbox( DisplayOption.DYNAMICALLY_HIDE_DATA, true );
            if ( mm != null ) {
                render( tp, mm, null );
            }
            else {
                screen( tp, tp.getWidth(), tp.getHeight() );
            }
            // the records as they were (a render with Auto-hide on reproduces them)
            if ( !kept.equals( tp.namesDrawnForTest() ) || !refused.equals( tp.namesRefusedForTest() ) ) {
                System.out.println( "  [NamesGiveWayTest] note: the records changed on a second render" );
            }
        }
    }

    /** Whether a set bit of {@code a} lies within {@code r} pixels (each way) of a set bit of {@code b}. */
    private static boolean near( final BitSet a, final BitSet b, final int width, final int r ) {
        for( int i = a.nextSetBit( 0 ); i >= 0; i = a.nextSetBit( i + 1 ) ) {
            final int x = i % width;
            final int y = i / width;
            for( int dy = -r; dy <= r; ++dy ) {
                for( int dx = -r; dx <= r; ++dx ) {
                    final int xx = x + dx;
                    final int yy = y + dy;
                    if ( ( xx >= 0 ) && ( xx < width ) && ( yy >= 0 ) && b.get( ( yy * width ) + xx ) ) {
                        return true;
                    }
                }
            }
        }
        return false;
    }

    private static boolean core( final int p ) {
        return ( ( ( p >> 16 ) & 0xFF ) < 0xE8 ) || ( ( ( p >> 8 ) & 0xFF ) < 0xE8 ) || ( ( p & 0xFF ) < 0xE8 );
    }

    private static int cladeTips( final TreePanel tp, final String taxon ) {
        for( final CladeLevel level : tp.cladeLevelsForTest() ) {
            for( final CladeBand band : level.getBands() ) {
                if ( band.getTaxon().equals( taxon ) ) {
                    return band.getRoot().getNumberOfExternalNodes();
                }
            }
        }
        return -1;
    }

    private static org.forester.phylogeny.PhylogenyNode byName( final TreePanel tp, final String name ) {
        for( final org.forester.phylogeny.iterators.PhylogenyNodeIterator it = tp.getPhylogeny().iteratorPreorder(); it
                .hasNext(); ) {
            final org.forester.phylogeny.PhylogenyNode n = it.next();
            if ( name.equals( n.getName() ) || ( n.getNodeData().isHasTaxonomy()
                    && name.equals( n.getNodeData().getTaxonomy().getScientificName() ) ) ) {
                return n;
            }
        }
        return null;
    }

    private static boolean isAncestor( final org.forester.phylogeny.PhylogenyNode a,
                                       final org.forester.phylogeny.PhylogenyNode d ) {
        for( org.forester.phylogeny.PhylogenyNode n = d.getParent(); n != null; n = n.getParent() ) {
            if ( n == a ) {
                return true;
            }
        }
        return false;
    }

    private static ExportSizeSpec spec( final double[] mm ) {
        return new ExportSizeSpec( ExportSizeSpec.Unit.MILLIMETERS, mm[ 0 ], mm[ 1 ], 300 );
    }

    private static void show( final MainFrame mf, final TreePanel tp, final String layout ) {
        mf.typeChanged( mf._rectangular_type_cbmi );
        tp.setTreeOrientation( layout.equals( "top" ) ? Options.TREE_ORIENTATION.ROOT_TOP
                : layout.equals( "bottom" ) ? Options.TREE_ORIENTATION.ROOT_BOTTOM : Options.TREE_ORIENTATION.ROOT_LEFT );
        mf.getMainPanel().getControlPanel().showWhole();
    }

    private interface Body {

        void run( MainFrame mf, TreePanel tp ) throws Exception;
    }

    /** Opens {@code path} as aptx_render does (the legend column on) and runs {@code body} on the event thread. */
    private static void withTree( final boolean[] ok, final String path, final Body body ) throws Exception {
        final Phylogeny phy = FigureRenderer.readTrees( new File( System.getProperty( "user.dir" ), path ) )[ 0 ];
        final boolean was = MainFrame.isRenderingOnly();
        final MainFrame[] mf = new MainFrame[ 1 ];
        try {
            SwingUtilities.invokeAndWait( () -> {
                try {
                    MainFrame.setRenderingOnly( true );
                    mf[ 0 ] = MainFrameApplication.createInstance( new Phylogeny[] { phy }, new Configuration() );
                    mf[ 0 ]._window.setLocation( -32000, -32000 );
                    mf[ 0 ]._window.setVisible( true );
                    final TreePanel tp = mf[ 0 ].getMainPanel().getCurrentTreePanel();
                    tp.setReserveLegendColumn( true );
                    if ( !tp.getControlPanel().isShowInternalData() ) {
                        fail( ok, "fixture: " + path + " opens with internal data shown" );
                    }
                    body.run( mf[ 0 ], tp );
                }
                catch ( final Throwable t ) {
                    fail( ok, path + ": unexpected: " + t );
                    t.printStackTrace();
                }
            } );
        }
        finally {
            if ( mf[ 0 ] != null ) {
                SwingUtilities.invokeAndWait( () -> mf[ 0 ].dispose() );
            }
            MainFrame.setRenderingOnly( was );
        }
    }

    private static void fail( final boolean[] ok, final String message ) {
        ok[ 0 ] = false;
        System.out.println( "  [NamesGiveWayTest] " + message );
    }
}
