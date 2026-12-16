package org.forester.archaeopteryx;

import java.awt.Color;
import java.awt.Graphics2D;
import java.awt.GraphicsEnvironment;
import java.awt.image.BufferedImage;
import java.io.File;
import java.nio.charset.StandardCharsets;
import java.nio.file.Files;
import java.util.ArrayList;
import java.util.Arrays;
import java.util.Collections;
import java.util.List;

import javax.swing.SwingUtilities;

import org.forester.archaeopteryx.TreePanel.CLADE_LABEL_ANGLE;
import org.forester.phylogeny.Phylogeny;
import org.forester.phylogeny.PhylogenyNode;
import org.forester.phylogeny.data.PropertiesList;
import org.forester.phylogeny.data.Property;
import org.forester.phylogeny.iterators.PhylogenyNodeIterator;

/**
 * Folding a clade, or looking at a subtree, changes neither which rows a clade's mark stands at nor a value's colour
 * (Christian, 2026-12-15, "yes" to the clade marks and the permanent colours).
 * <ul>
 * <li>MARKS ({@code TreePanel.cladeBandYRange}, {@code circularCladeAngleRange}): a clade's mark covers the rows the
 * clade has on screen -- a collapsed clade its wedge's whole row, which is taller than a tip's. Rows abut, so each
 * mark ends exactly where the next clade's rows begin; that is what is asked, in all five layouts
 * (an unrooted clade's rows are its wedge's angles). A clade
 * hidden inside a larger folded one has no mark of its own.</li>
 * <li>COLOURS: the values of a colour strip or a symbol column ({@code AnnotationColumns.ColorMemory}) and the states
 * of the ancestral pies keep the colours the whole tree gave them, in a view, with a clade collapsed, after a
 * deletion.</li>
 * </ul>
 */
public final class CollapsedMarksAndColorsTest {

    private static final Color FIRST  = new Color( 0x4E79A7 );
    private static final Color SECOND = new Color( 0xF28E2B );
    private static final Color THIRD  = new Color( 0xE15759 );
    private static final Color FOURTH = new Color( 0x76B7B2 );
    private static final Color FIFTH  = AptxUtil.TABLEAU_10[ 4 ];

    /** X: four Alpha tips; Y: B (seven Beta, six of them in B1) and G (two Gamma); Z: three tips of no genus.
     *  Hosts by tips: human 7 (B), avian 4 (X), horse 3 (Z), pig 2 (G). Locations: Asia, Americas, Africa, Europe. */
    static final String TREE = "<?xml version=\"1.0\" encoding=\"UTF-8\"?>\n"
            + "<phyloxml xmlns=\"http://www.phyloxml.org\"><phylogeny rooted=\"true\"><clade><name>root</name>\n"
            + clade( "X", tips( "a", 1, 4, "Alpha", "avian", "Asia" ) )
            + clade( "Y", clade( "B", clade( "B1", tips( "b", 1, 6, "Beta", "human", "Americas" ) )
                    + tips( "b", 7, 7, "Beta", "human", "Americas" ) )
                    + clade( "G", tips( "g", 1, 2, "Gamma", "pig", "Africa" ) ) )
            + clade( "Z", tips( "c", 1, 3, null, "horse", "Europe" ) ) + "</clade></phylogeny></phyloxml>\n";

    public static void main( final String[] args ) {
        final boolean ok = test();
        System.out.println( "CollapsedMarksAndColors: " + ( ok ? "OK." : "FAILED." ) );
        System.exit( ok ? 0 : 1 );
    }

    public static boolean test() {
        if ( GraphicsEnvironment.isHeadless() ) {
            return true;
        }
        final boolean[] ok = { true };
        final boolean was = MainFrame.isRenderingOnly();
        try {
            for( final LayoutIcon.Kind kind : new LayoutIcon.Kind[] { LayoutIcon.Kind.ROOT_LEFT,
                    LayoutIcon.Kind.ROOT_TOP, LayoutIcon.Kind.ROOT_BOTTOM, LayoutIcon.Kind.CIRCULAR, LayoutIcon.Kind.UNROOTED } ) {
                withTree( ok, ( mf, tp ) -> marks( ok, mf, tp, kind ) );
            }
            withTree( ok, ( mf, tp ) -> columnColours( ok, mf, tp ) );
            withTree( ok, ( mf, tp ) -> pieColours( ok, mf, tp ) );
        }
        catch ( final Exception e ) {
            e.printStackTrace();
            fail( ok, "exception: " + e );
        }
        finally {
            MainFrame.setRenderingOnly( was );
        }
        return ok[ 0 ];
    }

    // ---- the marks -------------------------------------------------------------------------------------------------

    private static void marks( final boolean[] ok, final MainFrame mf, final TreePanel tp, final LayoutIcon.Kind kind ) {
        tp.getControlPanel().getLayoutButton( kind ).doClick();
        tp.setCladeLevels( Collections.singletonList( new CladeLevel.Spec( "genus", CLADE_LABEL_ANGLE.VERTICAL ) ),
                           TreePanel.CLADE_VIS.BARS, true, TaxonSource.TREE );
        tp.setEdited( true );
        final String l = kind + ", ";
        final double[] x0 = rows( mf, tp, "X" );
        final double[] b0 = rows( mf, tp, "B" );
        abut( ok, l + "nothing collapsed", mf, tp, "X", "B", "G", "Z" );
        bars( ok, l + "nothing collapsed", tp, kind, true, "B", "G" );
        // a part of Beta folded: six tips in one row, taller than a tip's
        fold( tp, kind, "B1" );
        abut( ok, l + "B1 collapsed", mf, tp, "X", "B", "G", "Z" );
        abut( ok, l + "B1 collapsed, inside B", mf, tp, "X", "B1", "b7", "G" );
        final double[] b1 = rows( mf, tp, "B1" );
        final double[] b7 = rows( mf, tp, "b7" );
        if ( ( kind != LayoutIcon.Kind.UNROOTED ) // (there it takes one tip's share of the turn)
                && ( b1 != null ) && ( b7 != null ) && !( ( b1[ 1 ] - b1[ 0 ] ) > ( 1.5 * ( b7[ 1 ] - b7[ 0 ] ) ) ) ) {
            fail( ok, l + "precondition: the folded clade's row is taller than a tip's" );
        }
        bars( ok, l + "B1 collapsed", tp, kind, true, "B", "G" );
        fold( tp, kind, "B1" );
        // all of Beta folded: the mark is the wedge's row
        fold( tp, kind, "B" );
        abut( ok, l + "B collapsed", mf, tp, "X", "B", "G", "Z" );
        bars( ok, l + "B collapsed", tp, kind, true, "B", "G" );
        fold( tp, kind, "B" );
        // Beta and Gamma inside one folded clade: the wedge is neither's
        fold( tp, kind, "Y" );
        abut( ok, l + "Y collapsed", mf, tp, "X", "Y", "Z" );
        for( final String n : new String[] { "B", "G", "g1" } ) {
            if ( rows( mf, tp, n ) != null ) {
                fail( ok, l + "Y collapsed: " + n + ", hidden inside Y, has no rows of its own" );
            }
        }
        bars( ok, l + "Y collapsed", tp, kind, false, "B", "G" );
        bars( ok, l + "Y collapsed", tp, kind, true, "X" );
        fold( tp, kind, "Y" );
        if ( !near( x0, rows( mf, tp, "X" ) ) || !near( b0, rows( mf, tp, "B" ) ) ) {
            fail( ok, l + "uncollapsed again: the marks are back where they were" );
        }
    }

    /** Folds or unfolds; by way of root left where the layout itself refuses to (unrooted). */
    private static void fold( final TreePanel tp, final LayoutIcon.Kind kind, final String name ) {
        tp.getControlPanel().getLayoutButton( LayoutIcon.Kind.ROOT_LEFT ).doClick();
        final PhylogenyNode n = named( tp.getPhylogeny(), name );
        final boolean was = n.isCollapse();
        toggle( tp, name );
        if ( n.isCollapse() == was ) {
            throw new IllegalStateException( name + " was not folded or unfolded" );
        }
        tp.getControlPanel().getLayoutButton( kind ).doClick();
    }

    private static double[] rows( final MainFrame mf, final TreePanel tp, final String name ) {
        mf.showWhole();
        paint( tp );
        return tp.cladeMarkRowsForTest( named( tp.getPhylogeny(), name ) );
    }

    /** Each clade's rows end where the next one's begin. */
    private static void abut( final boolean[] ok, final String what, final MainFrame mf, final TreePanel tp,
                              final String... names ) {
        double[] before = null;
        for( int i = 0; i < names.length; ++i ) {
            final double[] r = rows( mf, tp, names[ i ] );
            if ( ( r == null ) || !( r[ 1 ] > r[ 0 ] ) ) {
                fail( ok, what + ": " + names[ i ] + " has rows on screen, got " + Arrays.toString( r ) );
                return;
            }
            if ( ( before != null ) && ( Math.abs( r[ 0 ] - before[ 1 ] ) > 0.01 ) ) {
                fail( ok, what + ": the rows of " + names[ i ] + " begin where those of " + names[ i - 1 ] + " end ("
                        + before[ 1 ] + "), got " + r[ 0 ] );
            }
            before = r;
        }
    }

    /** The bars as DRAWN: a clade's colour runs along its rows (root left), or is drawn at all (elsewhere). */
    private static void bars( final boolean[] ok, final String what, final TreePanel tp, final LayoutIcon.Kind kind,
                              final boolean drawn, final String... names ) {
        final BufferedImage img = paint( tp );
        for( final String name : names ) {
            final Color c = tp.rankLegendColor( "X".equals( name ) ? "Alpha" : "B".equals( name ) ? "Beta" : "Gamma" );
            if ( c == null ) {
                fail( ok, what + ": precondition: a colour for " + name );
                continue;
            }
            // the legend's swatch wears the colour too: a bar is the longest run, and longer than a swatch
            int best = 0;
            int top = -1;
            int count = 0;
            for( int x = 0; x < img.getWidth(); ++x ) {
                int run = 0;
                for( int y = 0; y < img.getHeight(); ++y ) {
                    if ( ( img.getRGB( x, y ) & 0xffffff ) == ( c.getRGB() & 0xffffff ) ) {
                        ++count;
                        if ( ++run > best ) {
                            best = run;
                            top = ( y - run ) + 1;
                        }
                    }
                    else {
                        run = 0;
                    }
                }
            }
            final int swatch = 130; // the legend's, 10 x 10, and room; the smallest mark (unrooted) is 9 x 9 more
            if ( !drawn ) {
                if ( count > swatch ) {
                    fail( ok, what + ": no bar for " + name + ", got " + count + " pixels of its colour" );
                }
            }
            else if ( count <= swatch ) {
                fail( ok, what + ": a bar for " + name + ", got " + count + " pixels of its colour" );
            }
            else if ( kind == LayoutIcon.Kind.ROOT_LEFT ) {
                final double[] r = tp.cladeMarkRowsForTest( named( tp.getPhylogeny(), name ) );
                if ( ( r == null ) || ( Math.abs( top - r[ 0 ] ) > 2 ) || ( Math.abs( ( top + best ) - r[ 1 ] ) > 2 ) ) {
                    fail( ok, what + ": the bar of " + name + " is drawn along its rows " + Arrays.toString( r )
                            + ", got " + top + " to " + ( top + best ) );
                }
            }
        }
    }

    // ---- the colours -----------------------------------------------------------------------------------------------

    private static void columnColours( final boolean[] ok, final MainFrame mf, final TreePanel tp ) {
        columns( tp );
        colours( ok, "whole tree", mf, tp, "Human", FIRST, "Avian", SECOND, "Horse", THIRD, "Pig", FOURTH );
        toggle( tp, "B" ); // the commonest host is hidden
        colours( ok, "B collapsed", mf, tp, "Human", null, "Avian", SECOND, "Horse", THIRD, "Pig", FOURTH );
        toggle( tp, "B" );
        view( ok, tp, "Z" );
        colours( ok, "view of Z", mf, tp, "Horse", THIRD, "Avian", null );
        tp.runNodeMenuEntry( NodeMenuEntry.SUBTREE, tp.getPhylogeny().getRoot() );
        colours( ok, "back on the whole tree", mf, tp, "Human", FIRST, "Avian", SECOND, "Horse", THIRD, "Pig", FOURTH );
        // Reset forgets them: dealt afresh by what is shown then
        tp.clearAnnotationColumns();
        view( ok, tp, "Z" );
        columns( tp );
        colours( ok, "after a reset, columns chosen in the view of Z", mf, tp, "Horse", FIRST );
        tp.runNodeMenuEntry( NodeMenuEntry.SUBTREE, tp.getPhylogeny().getRoot() );
        colours( ok, "... then the whole tree: horse keeps it, the others follow", mf, tp, "Horse", FIRST, "Human", SECOND,
                 "Avian", THIRD, "Pig", FOURTH );
    }

    private static void columns( final TreePanel tp ) {
        final List<AnnotationColumns.ColumnSpec> s = new ArrayList<>();
        s.add( new AnnotationColumns.ColumnSpec( "lab:host", AnnotationColumns.Type.COLOR_STRIP ) );
        s.add( new AnnotationColumns.ColumnSpec( "lab:host2", AnnotationColumns.Type.SYMBOL ) );
        tp.setAnnotationColumns( s );
    }

    private static void colours( final boolean[] ok, final String what, final MainFrame mf, final TreePanel tp,
                                 final Object... value_colour ) {
        mf.showWhole(); // a collapse can push the columns past the window's edge (its wedge's label is longer)
        final BufferedImage img = paint( tp );
        final AnnotationColumns ac = tp.annotationColumnsForTest();
        if ( ( ac == null ) || ( ac.size() != 2 ) ) {
            fail( ok, what + ": precondition: two columns" );
            return;
        }
        for( int i = 0; i < value_colour.length; i += 2 ) {
            final Color want = (Color) value_colour[ i + 1 ];
            for( int c = 0; c < 2; ++c ) {
                final Color got = ac.getColumn( c ).getScheme().getValueColors().get( value_colour[ i ] );
                if ( ( want == null ) ? ( got != null ) : !want.equals( got ) ) {
                    fail( ok, what + ": " + ac.getColumn( c ).getType() + " column: " + value_colour[ i ] + " is " + want
                            + ", got " + got );
                }
            }
            if ( want != null ) {
                int count = 0;
                for( int x = 0; x < img.getWidth(); ++x ) {
                    for( int y = 0; y < img.getHeight(); ++y ) {
                        count += ( ( img.getRGB( x, y ) & 0xffffff ) == ( want.getRGB() & 0xffffff ) ) ? 1 : 0;
                    }
                }
                if ( count < 50 ) {
                    fail( ok, what + ": cells drawn in the colour of " + value_colour[ i ] + ", got " + count + " pixels" );
                }
            }
        }
    }

    private static void pieColours( final boolean[] ok, final MainFrame mf, final TreePanel tp ) {
        tp.setAncestralPieTrait( "location" );
        pies( ok, "whole tree", tp, "Africa", FIRST, "Americas", SECOND, "Asia", THIRD, "Europe", FOURTH );
        view( ok, tp, "X" );
        pies( ok, "view of X", tp, "Asia", THIRD, "Africa", null );
        // chosen in the view: still the whole tree's colours
        tp.setAncestralPieTrait( null );
        tp.setAncestralPieTrait( "location" );
        pies( ok, "chosen in the view of X", tp, "Asia", THIRD, "Africa", null );
        tp.runNodeMenuEntry( NodeMenuEntry.SUBTREE, tp.getPhylogeny().getRoot() );
        pies( ok, "back on the whole tree", tp, "Africa", FIRST, "Americas", SECOND, "Asia", THIRD, "Europe", FOURTH );
        // Undo inside a view shows a COPY the whole tree never sees: a state written there still gets its own colour
        view( ok, tp, "X" );
        tp.pushUndoCheckpoint( "Test" );
        mf.undo();
        final PropertiesList written = new PropertiesList(); // (a new list, as the editors write: a copy shares its properties)
        written.addProperty( new Property( "beast:location", "Oceania", "", "xsd:string", Property.AppliesTo.NODE ) );
        named( tp.getPhylogeny(), "a1" ).getNodeData().setProperties( written );
        tp.rebuildAncestralPieColors();
        pies( ok, "a state written after an undo in the view of X", tp, "Asia", THIRD, "Oceania", FIFTH );
        tp.runNodeMenuEntry( NodeMenuEntry.SUBTREE, tp.getPhylogeny().getRoot() );
        if ( TreePanelUtil.collectAncestralStates( tp.getPhylogeny(), "location" ).contains( "Oceania" ) ) {
            fail( ok, "precondition: the whole tree never saw the state written in the view" );
        }
        // a deletion recolours nothing; choosing the trait again deals afresh
        tp.getPhylogeny().deleteSubtree( named( tp.getPhylogeny(), "G" ), true );
        tp.rebuildAncestralPieColors();
        pies( ok, "Africa deleted", tp, "Africa", null, "Americas", SECOND, "Asia", THIRD, "Europe", FOURTH );
        tp.setAncestralPieTrait( null );
        tp.setAncestralPieTrait( "location" );
        pies( ok, "Africa deleted, the trait chosen again", tp, "Americas", FIRST, "Asia", SECOND, "Europe", THIRD );
    }

    private static void pies( final boolean[] ok, final String what, final TreePanel tp, final Object... state_colour ) {
        for( int i = 0; i < state_colour.length; i += 2 ) {
            final Color got = tp.ancestralPieColor( (String) state_colour[ i ] );
            if ( !java.util.Objects.equals( state_colour[ i + 1 ], got ) ) {
                fail( ok, "pies, " + what + ": " + state_colour[ i ] + " is " + state_colour[ i + 1 ] + ", got " + got );
            }
        }
    }

    // ---- fixtures --------------------------------------------------------------------------------------------------

    private static void toggle( final TreePanel tp, final String name ) {
        tp.runNodeMenuEntry( NodeMenuEntry.COLLAPSE_UNCOLLAPSE, named( tp.getPhylogeny(), name ) );
    }

    private static void view( final boolean[] ok, final TreePanel tp, final String name ) {
        tp.runNodeMenuEntry( NodeMenuEntry.SUBTREE, named( tp.getPhylogeny(), name ) );
        if ( !tp.isCurrentTreeIsSubtree() ) {
            fail( ok, "precondition: the view of " + name );
        }
    }

    private static boolean near( final double[] a, final double[] b ) {
        return ( a != null ) && ( b != null ) && ( Math.abs( a[ 0 ] - b[ 0 ] ) < 0.5 ) && ( Math.abs( a[ 1 ] - b[ 1 ] ) < 0.5 );
    }

    private static PhylogenyNode named( final Phylogeny phy, final String name ) {
        for( final PhylogenyNodeIterator it = phy.iteratorPreorder(); it.hasNext(); ) {
            final PhylogenyNode n = it.next();
            if ( name.equals( n.getName() ) ) {
                return n;
            }
        }
        throw new IllegalArgumentException( "no node " + name );
    }

    private interface Body {

        void run( MainFrame mf, TreePanel tp ) throws Exception;
    }

    private static void withTree( final boolean[] ok, final Body body ) throws Exception {
        final File f = File.createTempFile( "collapsed-marks", ".xml" );
        final MainFrame[] mf = { null };
        try {
            Files.write( f.toPath(), TREE.getBytes( StandardCharsets.UTF_8 ) );
            final Phylogeny phy = FigureRenderer.readTrees( f )[ 0 ];
            SwingUtilities.invokeAndWait( () -> {
                MainFrame.setRenderingOnly( true );
                mf[ 0 ] = MainFrameApplication.createInstance( new Phylogeny[] { phy }, new Configuration(), "marks" );
            } );
            TestWindows.settle( mf[ 0 ]._window, 900, 700 );
            SwingUtilities.invokeAndWait( () -> {
                try {
                    final TreePanel tp = mf[ 0 ].getMainPanel().getCurrentTreePanel();
                    tp.setColorByPropertyRef( null );
                    tp.getControlPanel().getLayoutButton( LayoutIcon.Kind.ROOT_LEFT ).doClick();
                    mf[ 0 ].showWhole();
                    body.run( mf[ 0 ], tp );
                }
                catch ( final Exception e ) {
                    e.printStackTrace();
                    fail( ok, "exception: " + e );
                }
            } );
        }
        finally {
            if ( mf[ 0 ] != null ) {
                SwingUtilities.invokeAndWait( () -> mf[ 0 ]._window.dispose() );
            }
            f.delete();
        }
    }

    private static BufferedImage paint( final TreePanel tp ) {
        final BufferedImage img = new BufferedImage( Math.max( 1, tp.getWidth() ), Math.max( 1, tp.getHeight() ),
                                                     BufferedImage.TYPE_INT_RGB );
        final Graphics2D g = img.createGraphics();
        tp.printAll( g );
        g.dispose();
        return img;
    }

    private static String clade( final String name, final String inside ) {
        return "<clade><name>" + name + "</name><branch_length>1</branch_length>" + inside + "</clade>\n";
    }

    private static String tips( final String prefix, final int from, final int to, final String genus, final String host,
                                final String location ) {
        final StringBuilder sb = new StringBuilder();
        for( int i = from; i <= to; ++i ) {
            sb.append( "<clade><name>" + prefix + i + "</name><branch_length>1</branch_length>"
                    + ( ( genus == null ) ? "" : prop( "ncbi:genus", genus ) ) + prop( "lab:host", host )
                    + prop( "lab:host2", host ) + prop( "beast:location", location ) + "</clade>\n" );
        }
        return sb.toString();
    }

    private static String prop( final String ref, final String value ) {
        return "<property ref=\"" + ref + "\" datatype=\"xsd:string\" applies_to=\"node\">" + value + "</property>";
    }

    private static void fail( final boolean[] ok, final String message ) {
        ok[ 0 ] = false;
        System.out.println( "  [CollapsedMarksAndColorsTest] " + message );
    }
}
