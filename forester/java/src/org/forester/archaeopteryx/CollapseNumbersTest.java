package org.forester.archaeopteryx;

import java.awt.Color;
import java.awt.Graphics2D;
import java.awt.GraphicsEnvironment;
import java.awt.Rectangle;
import java.awt.event.MouseEvent;
import java.awt.image.BufferedImage;
import java.io.File;
import java.nio.charset.StandardCharsets;
import java.nio.file.Files;
import java.util.ArrayList;
import java.util.Arrays;
import java.util.Collections;
import java.util.List;
import java.util.Set;
import java.util.TreeSet;

import javax.swing.SwingUtilities;

import org.forester.archaeopteryx.AptxUtil.GraphicsExportType;
import org.forester.archaeopteryx.TreePanel.CLADE_LABEL_ANGLE;
import org.forester.phylogeny.Phylogeny;
import org.forester.phylogeny.PhylogenyNode;
import org.forester.phylogeny.iterators.PhylogenyNodeIterator;

/**
 * Collapsing a clade changes the drawing, never a number (Christian, 2026-12-16, "i approve"; the joint rule with
 * Archaeopteryx.js).
 * <ul>
 * <li>NUMBERS: the legend rows of Color by, their order, counts and colours, a gradient's range and whether a field IS a
 * gradient, Size by's range, a colour strip's and a heat map's scale, the alignment's conservation and consensus, the
 * domain and gene-family legends -- the same with any clade collapsed, in all five layouts. A SUBTREE view is another
 * question and has its own numbers.</li>
 * <li>GREYED ROWS: a row only tips inside collapsed clades carry keeps its place, its count and its clicks; its swatch
 * and text are drawn far towards the legend's background, in an opaque colour, on screen and in an export; hovering it
 * says so. A value a tip on screen carries too is not greyed. A legend whose rows are all greyed stays.</li>
 * </ul>
 */
public final class CollapseNumbersTest {

    private static final Color FIRST  = new Color( 0x4E79A7 );
    private static final Color SECOND = new Color( 0xF28E2B );

    /** X: four tips; Y: B (seven, six of them in B1) and G (two); Z: three. Hosts by tips: human 7 (B), avian 4 (X),
     *  horse 3 (Z), pig 2 (G). "lab:year" sixteen years, "lab:load" 1..160, "lab:only" in B alone. The alignment's
     *  first column: A in B, C elsewhere. Domains: Kin in X and B, SH2 in B, PH in G. No genus in Z. */
    private static final String TREE   = "<?xml version=\"1.0\" encoding=\"UTF-8\"?>\n"
            + "<phyloxml xmlns=\"http://www.phyloxml.org\"><phylogeny rooted=\"true\"><clade><name>root</name>\n"
            + clade( "X", tips( "a", 1, 4, 2001, 1, "Alpha", "avian", "Asia", "CKQL", "Kin" ) )
            + clade( "Y", clade( "B", clade( "B1", tips( "b", 1, 6, 1950, 100, "Beta", "human", "Americas", "AKQL", "Kin", "SH2" ) )
                    + tips( "b", 7, 7, 1950, 100, "Beta", "human", "Americas", "AKQL", "Kin", "SH2" ) )
                    + clade( "G", tips( "g", 1, 2, 2020, 20, "Gamma", "pig", "Africa", "CKQL", "PH" ) ) )
            + clade( "Z", tips( "c", 1, 3, 2010, 157, null, "horse", "Europe", "CKQL" ) )
            + "</clade></phylogeny></phyloxml>\n";

    /** "South" is in clade Y alone: at its root and at its tips. */
    private static final String PIES   = small( pie( "X", "North", "p1", "p2" ) + pie( "Y", "South", "q1", "q2" ) );
    /** Species "Same" is in clade Y alone; the GENUS of that name is in clade X. */
    private static final String RANKS  = small( ranked( "X", "Same", "Other", "p1", "p2" ) + ranked( "Y", "More", "Same", "q1", "q2" ) );

    /** Genus by the clades: Alpha x1 x2, Beta y1 y2; by the field: Alpha x1 y2, Beta x2 y1. The same counts. */
    private static final String REPEAT = small( "<clade><name>X</name>" + genusTip( "x1", "Alpha", "Alpha" )
            + genusTip( "x2", "Alpha", "Beta" ) + "</clade><clade><name>Y</name>" + genusTip( "y1", "Beta", "Beta" )
            + genusTip( "y2", "Beta", "Alpha" ) + "</clade>" );
    /** The fixture of Archaeopteryx.js (its c22f803), with the rows it reports: X's own genus places a2 too. */
    private static final String JOINT  = small( "<clade><name>X</name>" + genus( "Alpha" ) + hostTip( "a1", "Alpha", "h1" )
            + hostTip( "a2", null, "h1" ) + hostTip( "a3", "Alpha", "h1" ) + hostTip( "a4", "Alpha", "h1" )
            + "</clade><clade><name>Y</name>" + hostTip( "b1", "Beta", "h2" ) + hostTip( "b2", "Beta", "h2" )
            + hostTip( "b3", "Beta", "h2" ) + hostTip( "b4", "Beta", "h2" ) + "<clade><name>W</name>"
            + hostTip( "w1", null, null ) + hostTip( "w2", null, null ) + "</clade></clade><clade><name>Z</name>"
            + hostTip( "z1", null, null ) + hostTip( "z2", null, null ) + hostTip( "z3", null, null ) + "</clade>" );

    private static final LayoutIcon.Kind[] LAYOUTS = { LayoutIcon.Kind.ROOT_LEFT, LayoutIcon.Kind.ROOT_TOP,
            LayoutIcon.Kind.ROOT_BOTTOM, LayoutIcon.Kind.CIRCULAR, LayoutIcon.Kind.UNROOTED };

    public static void main( final String[] args ) {
        final boolean ok = test();
        System.out.println( "CollapseNumbers: " + ( ok ? "OK." : "FAILED." ) );
        System.exit( ok ? 0 : 1 );
    }

    public static boolean test() {
        if ( GraphicsEnvironment.isHeadless() ) {
            return true;
        }
        final boolean[] ok = { true };
        final boolean was = MainFrame.isRenderingOnly();
        try {
            withTree( ok, TREE, ( mf, tp ) -> numbers( ok, tp ) );
            for( final LayoutIcon.Kind kind : LAYOUTS ) {
                withTree( ok, TREE, ( mf, tp ) -> colorByRows( ok, mf, tp, kind ) );
                withTree( ok, TREE, ( mf, tp ) -> rankRows( ok, mf, tp, kind ) );
            }
            withTree( ok, TREE, ( mf, tp ) -> columnAndPieRows( ok, mf, tp ) );
            withTree( ok, PIES, ( mf, tp ) -> pieOfACollapsedRoot( ok, mf, tp ) );
            withTree( ok, RANKS, ( mf, tp ) -> oneNameAtTwoRanks( ok, mf, tp ) );
            withTree( ok, REPEAT, ( mf, tp ) -> legendsThatDifferInGreyOnly( ok, mf, tp ) );
            withTree( ok, JOINT, ( mf, tp ) -> jointNumbers( ok, mf, tp ) );
            withTree( ok, TREE, ( mf, tp ) -> gradientAndOneClade( ok, mf, tp ) );
            withTree( ok, TREE, ( mf, tp ) -> exportAndOverlap( ok, mf, tp ) );
            withTree( ok, TREE, ( mf, tp ) -> domainRows( ok, mf, tp ) );
            final String genomes = new String( Files.readAllBytes( new File( System.getProperty( "user.dir" ),
                                                                    "forester/demo/genome-regions.xml" ).toPath() ),
                                      StandardCharsets.UTF_8 );
            withTree( ok, genomes, ( mf, tp ) -> geneRows( ok, mf, tp ) );
            withTree( ok, genomes, ( mf, tp ) -> viewOfACollapsedClade( ok, mf, tp ) );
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

    // ---- the numbers -----------------------------------------------------------------------------------------------

    private static void numbers( final boolean[] ok, final TreePanel tp ) {
        tp.setSizeByPropertyRef( "lab:load" );
        final List<AnnotationColumns.ColumnSpec> s = new ArrayList<>();
        s.add( new AnnotationColumns.ColumnSpec( "lab:host", AnnotationColumns.Type.COLOR_STRIP ) );
        s.add( new AnnotationColumns.ColumnSpec( "lab:load", AnnotationColumns.Type.HEATMAP ) );
        s.add( new AnnotationColumns.ColumnSpec( "lab:load", AnnotationColumns.Type.BAR ) );
        tp.setAnnotationColumns( s );
        tp.getControlPanel().setCheckbox( DisplayOption.SHOW_MSA, true );
        // read by hand off the fixture, so that a rule wrong in both states is seen
        final String whole = snapshot( tp );
        for( final String part : new String[] { "{Human=7, Avian=4, Horse=3, Pig=2}", "year 1951..2022 gradient",
                "size 2.0..160.0", "strip {Human=7, Avian=4, Horse=3, Pig=2}", "heat map 2..160", "bar 2..160",
                "column 1 0.5625 C", "[Kin (11), SH2 (7), PH (2)]" } ) {
            if ( !whole.contains( part ) ) {
                fail( ok, "the whole tree's numbers hold \"" + part + "\", got\n" + whole );
            }
        }
        for( final String[] folded : new String[][] { { "B1" }, { "B" }, { "X" }, { "Y" }, { "Z" }, { "X", "Y" },
                { "B1", "Y" } } ) {
            for( final String n : folded ) {
                toggle( tp, n );
            }
            final String now = snapshot( tp );
            if ( !whole.equals( now ) ) {
                fail( ok, Arrays.toString( folded ) + " collapsed: every number is the open tree's\n" + whole + "got\n" + now );
            }
            for( int i = folded.length; --i >= 0; ) {
                toggle( tp, folded[ i ] );
            }
        }
        // a subtree view asks another question, and a clade collapsed inside it changes nothing there either
        tp.runNodeMenuEntry( NodeMenuEntry.SUBTREE, named( tp, "Y" ) );
        final String view = snapshot( tp );
        for( final String part : new String[] { "{Human=7, Pig=2}", "size 21.0..107.0", "heat map 21..107",
                "column 1 0.7777", "[Kin (7), SH2 (7), PH (2)]" } ) {
            if ( !view.contains( part ) ) {
                fail( ok, "the view of Y holds its own numbers, \"" + part + "\", got\n" + view );
            }
        }
        toggle( tp, "B" );
        if ( !view.equals( snapshot( tp ) ) ) {
            fail( ok, "B collapsed in the view of Y: the view's numbers stay\n" + view + "got\n" + snapshot( tp ) );
        }
    }

    private static String snapshot( final TreePanel tp ) {
        final StringBuilder sb = new StringBuilder();
        tp.setColorByPropertyRef( "lab:host" );
        final PropertyColorScheme host = tp.getPropertyColorScheme();
        sb.append( "host " + counts( host ) + " " + host.getValueColors() + " no value " + host.missingCount() + "\n" );
        tp.setColorByPropertyRef( "lab:year" );
        final PropertyColorScheme year = tp.getPropertyColorScheme();
        sb.append( "year " + ( year.isGradient() ? year.getGradientMinLabel() + ".." + year.getGradientMaxLabel()
                + " gradient" : "colours " + year.getValueColors() ) + " switchable " + tp.isColorBySwitchable() + "\n" );
        tp.setColorByPropertyRef( "lab:only" );
        sb.append( "only " + counts( tp.getPropertyColorScheme() ) + " no value " + tp.getPropertyColorScheme().missingCount()
                + "\n" );
        tp.setColorByPropertyRef( null );
        final PropertySizeScale size = tp.getPropertySizeScale();
        sb.append( "size " + size.getMinValue() + ".." + size.getMaxValue() + "\n" );
        final AnnotationColumns ac = tp.annotationColumnsForTest();
        final PropertyColorScheme strip = ac.getColumn( 0 ).getScheme();
        sb.append( "strip " + counts( strip ) + " " + strip.getValueColors() + "\n" );
        for( int c = 1; c < 3; ++c ) {
            final PropertyColorScheme scale = ac.getColumn( c ).getScheme();
            sb.append( ( ( c == 1 ) ? "heat map " : "bar " ) + scale.getGradientMinLabel() + ".." + scale.getGradientMaxLabel()
                    + "\n" );
        }
        for( int i = 0; i < 4; ++i ) {
            sb.append( "column " + ( i + 1 ) + " " + tp.msaConservationScoreForTest( i ) + " " + tp.msaConsensusForTest( i )
                    + "\n" );
        }
        sb.append( "domains " + tp.domainLegendRowsForTest() + "\n" );
        return sb.toString();
    }

    private static String counts( final PropertyColorScheme s ) {
        final java.util.Map<String, Integer> m = new java.util.LinkedHashMap<>(); // in the legend's order
        for( final String v : s.getValueColors().keySet() ) {
            m.put( v, s.getValueCounts().get( v ) );
        }
        return m.toString();
    }

    // ---- the greyed rows -------------------------------------------------------------------------------------------

    private static void colorByRows( final boolean[] ok, final MainFrame mf, final TreePanel tp, final LayoutIcon.Kind kind ) {
        final String l = kind + ", Color by host, ";
        tp.setColorByPropertyRef( "lab:host" );
        tp.getControlPanel().getLayoutButton( kind ).doClick();
        greyed( ok, l + "nothing collapsed", mf, tp );
        fold( tp, kind, "B1" ); // b7 still shows human
        greyed( ok, l + "B1 collapsed", mf, tp );
        fold( tp, kind, "B1" );
        fold( tp, kind, "Y" );
        greyed( ok, l + "Y collapsed", mf, tp, "Human", "Pig" );
        final List<String> rows = tp.legendRowLabelsForTest();
        if ( !Arrays.asList( "Human", "Avian", "Horse", "Pig" ).equals( rows ) ) {
            fail( ok, l + "Y collapsed: the rows keep their places, got " + rows );
        }
        // the swatch: the value's colour far towards the background, opaque; the rows in the open in their own colour
        final BufferedImage img = paint( tp );
        final Color bg = tp.getBackground();
        final Color want = new Color( mix( FIRST.getRed(), bg.getRed() ), mix( FIRST.getGreen(), bg.getGreen() ),
                                      mix( FIRST.getBlue(), bg.getBlue() ) );
        final Rectangle first = tp.greyedLegendRowsForTest().get( 0 );
        final int x = first.x + 5;
        final int y = first.y + ( first.height / 2 );
        if ( !near( want, new Color( img.getRGB( x, y ) ) ) ) {
            fail( ok, l + "Y collapsed: Human's swatch is " + want + ", got " + new Color( img.getRGB( x, y ) ) );
        }
        final int row = tp.legendFirstRowCenterYForTest();
        final int pitch = tp.greyedLegendRowsForTest().get( 1 ).y - first.y; // Human is row 0, Pig row 3
        if ( !near( SECOND, new Color( img.getRGB( x, row + ( pitch / 3 ) ) ) ) ) {
            fail( ok, l + "Y collapsed: Avian's swatch keeps its colour, got " + new Color( img.getRGB( x, row + ( pitch / 3 ) ) ) );
        }
        // an export greys too, and leaves the screen's hover as it was
        final Rectangle page = new Rectangle( 0, 0, 600, 400 );
        final BufferedImage out = new BufferedImage( page.width, page.height, BufferedImage.TYPE_INT_RGB );
        final Graphics2D g = out.createGraphics();
        tp.drawLegendForTest( g, page, false );
        g.dispose();
        if ( ( count( out, want ) < 60 ) || ( count( out, FIRST ) > 0 ) || ( count( out, SECOND ) < 60 ) ) {
            fail( ok, l + "Y collapsed: an export draws Human's swatch greyed and Avian's not: " + count( out, want ) + ", "
                    + count( out, FIRST ) + ", " + count( out, SECOND ) );
        }
        if ( tp.greyedLegendRowsForTest().size() != 2 ) {
            fail( ok, l + "Y collapsed: an export leaves the screen's greyed rows alone" );
        }
        // a greyed row can still be recoloured
        final String value = tp.legendValueAtForTest( at( tp, first.x + 20, y ) );
        if ( !"Human".equals( value ) ) {
            fail( ok, l + "Y collapsed: a click on the greyed row means Human, got " + value );
        }
        fold( tp, kind, "Y" );
        greyed( ok, l + "Y open again", mf, tp );
    }

    private static void rankRows( final boolean[] ok, final MainFrame mf, final TreePanel tp, final LayoutIcon.Kind kind ) {
        tp.getControlPanel().getLayoutButton( kind ).doClick();
        // the clade bars' own key
        tp.setCladeLevels( Collections.singletonList( new CladeLevel.Spec( "genus", CLADE_LABEL_ANGLE.VERTICAL ) ),
                           TreePanel.CLADE_VIS.BARS, true, TaxonSource.TREE );
        tp.setEdited( true );
        rankRows( ok, mf, tp, kind, kind + ", clade bars, " );
        tp.clearCladeBands();
        // Colorize Subtrees
        if ( tp.colorByRank( "genus", TaxonSource.TREE ) < 3 ) {
            fail( ok, "precondition: Colorize Subtrees by genus" );
        }
        rankRows( ok, mf, tp, kind, kind + ", Colorize Subtrees, " );
    }

    private static void rankRows( final boolean[] ok, final MainFrame mf, final TreePanel tp, final LayoutIcon.Kind kind,
                                  final String l ) {
        greyed( ok, l + "nothing collapsed", mf, tp );
        fold( tp, kind, "B1" );
        greyed( ok, l + "B1 collapsed", mf, tp );
        fold( tp, kind, "B1" );
        fold( tp, kind, "Y" );
        greyed( ok, l + "Y collapsed", mf, tp, "Beta", "Gamma" );
        fold( tp, kind, "Y" );
        fold( tp, kind, "Z" ); // the three tips of no genus: the "no value" row (no value of its own to click)
        greyed( ok, l + "Z collapsed", mf, tp, NO_VALUE );
        fold( tp, kind, "Z" );
    }

    private static void columnAndPieRows( final boolean[] ok, final MainFrame mf, final TreePanel tp ) {
        tp.setAnnotationColumns( Collections.singletonList( new AnnotationColumns.ColumnSpec( "lab:host",
                                                                                              AnnotationColumns.Type.COLOR_STRIP ) ) );
        paint( mf, tp );
        final java.awt.Point header = tp.annotationHeaderMidpointForTest( 0 );
        if ( ( header == null ) || !tp.handleAnnotationHeaderClick( at( tp, header.x, header.y ) ) ) {
            fail( ok, "precondition: a click on the strip's header shows its legend" );
        }
        toggle( tp, "Y" );
        greyed( ok, "colour strip, Y collapsed", mf, tp, "Human", "Pig" );
        tp.clearAnnotationColumns();
        // the pies: no row of their own to click, so the rows are counted
        tp.setAncestralPieTrait( "location" );
        greyed( ok, "pies, Y collapsed", mf, tp, NO_VALUE, NO_VALUE );
        toggle( tp, "Y" );
        greyed( ok, "pies, nothing collapsed", mf, tp );
    }

    /** A collapsed clade's own root has its pie in the rectangular layouts and none in the radial ones. */
    private static void pieOfACollapsedRoot( final boolean[] ok, final MainFrame mf, final TreePanel tp ) {
        tp.setAncestralPieTrait( "location" );
        toggle( tp, "Y" );
        for( final LayoutIcon.Kind kind : LAYOUTS ) {
            tp.getControlPanel().getLayoutButton( kind ).doClick();
            final boolean radial = ( kind == LayoutIcon.Kind.CIRCULAR ) || ( kind == LayoutIcon.Kind.UNROOTED );
            greyed( ok, kind + ", pies, a state at the collapsed clade's root too", mf, tp,
                    radial ? new String[] { NO_VALUE } : new String[ 0 ] );
        }
        tp.getControlPanel().getLayoutButton( LayoutIcon.Kind.ROOT_LEFT ).doClick();
        greyed( ok, "root left again, pies, a state at the collapsed clade's root too", mf, tp );
        // a figure sets the panel's layout itself, with no refresh of its own
        tp.setPhylogenyGraphicsType( Options.PHYLOGENY_GRAPHICS_TYPE.CIRCULAR );
        paint( tp );
        if ( tp.greyedLegendRowsForTest().size() != 1 ) {
            fail( ok, "pies, the layout set on the panel: one row is greyed, got " + tp.greyedLegendRowsForTest() );
        }
    }

    /** Two ranks with one name between them: its one row is the finer rank's, and that rank alone decides. */
    private static void oneNameAtTwoRanks( final boolean[] ok, final MainFrame mf, final TreePanel tp ) {
        tp.setCladeLevels( Arrays.asList( new CladeLevel.Spec( "genus", CLADE_LABEL_ANGLE.VERTICAL ),
                                          new CladeLevel.Spec( "species", CLADE_LABEL_ANGLE.VERTICAL ) ),
                           TreePanel.CLADE_VIS.BARS, true, TaxonSource.TREE );
        tp.setEdited( true );
        paint( mf, tp );
        if ( !"species".equals( tp.rankLegendRankForTest( "Same" ) ) ) {
            fail( ok, "precondition: the row Same is the species', got " + tp.rankLegendRankForTest( "Same" ) );
        }
        greyed( ok, "two ranks, nothing collapsed", mf, tp );
        toggle( tp, "Y" );
        greyed( ok, "two ranks, Y collapsed", mf, tp, "More", "Same" );
        toggle( tp, "Y" );
        toggle( tp, "X" );
        greyed( ok, "two ranks, X collapsed", mf, tp, "Other" );
    }

    /** A rank legend with the Color-by legend's taxa, colours and counts is not drawn -- unless their greyed rows differ. */
    private static void legendsThatDifferInGreyOnly( final boolean[] ok, final MainFrame mf, final TreePanel tp ) {
        tp.setColorByPropertyRef( "lab:genus" );
        genusBars( tp );
        paint( mf, tp );
        if ( !tp.rankLegendRepeatsColorByForTest() ) {
            fail( ok, "precondition: nothing collapsed, the two legends are one" );
        }
        toggle( tp, "Y" );
        greyed( ok, "two legends with the same counts, Y collapsed", mf, tp, "Beta" ); // the clade legend's own row
        if ( tp.rankLegendRepeatsColorByForTest() ) {
            fail( ok, "Y collapsed: Beta is greyed in the clade legend alone, so both are drawn" );
        }
        toggle( tp, "Y" );
        paint( mf, tp );
        if ( !tp.rankLegendRepeatsColorByForTest() ) {
            fail( ok, "Y open again, the two legends are one again" );
        }
    }

    /** The numbers Archaeopteryx.js reports for its own fixture (2026-12-16). */
    private static void jointNumbers( final boolean[] ok, final MainFrame mf, final TreePanel tp ) {
        tp.setColorByPropertyRef( "lab:host" );
        genusBars( tp );
        final String whole = "Host {H1=4, H2=4} no value 5; clades Alpha 4, Beta 4, no value 5; greyed ";
        joint( ok, mf, tp, "whole tree", whole + "[]" );
        toggle( tp, "X" );
        joint( ok, mf, tp, "X collapsed", whole + "[Alpha, H1]" );
        toggle( tp, "Y" );
        toggle( tp, "Z" );
        joint( ok, mf, tp, "X, Y and Z collapsed", whole + "[no value, no value, Alpha, Beta, H1, H2]" );
        toggle( tp, "X" );
        toggle( tp, "Y" );
        toggle( tp, "Z" );
        tp.runNodeMenuEntry( NodeMenuEntry.SUBTREE, named( tp, "Y" ) );
        toggle( tp, "W" );
        joint( ok, mf, tp, "the view of Y, W collapsed",
               "Host {H2=4} no value 2; clades Beta 4, no value 2; greyed [no value, no value]" );
        toggle( tp, "W" );
        tp.runNodeMenuEntry( NodeMenuEntry.SUBTREE, named( tp, "W" ) );
        joint( ok, mf, tp, "the view of W", "Host {} no value 2; clades none; greyed []" );
    }

    private static void joint( final boolean[] ok, final MainFrame mf, final TreePanel tp, final String what, final String want ) {
        paint( mf, tp );
        final PropertyColorScheme host = tp.getPropertyColorScheme();
        final StringBuilder clades = new StringBuilder();
        for( final String taxon : new TreeSet<>( tp.hasRankLegend() ? tp.rankLegendColorsForTest().keySet() : Collections.<String>emptySet() ) ) {
            clades.append( taxon + " " + tp.rankLegendCount( taxon ) + ", " );
        }
        final List<String> grey = new ArrayList<>();
        for( final Rectangle r : tp.greyedLegendRowsForTest() ) {
            final String v = tp.legendValueAtForTest( at( tp, (int) r.getCenterX(), (int) r.getCenterY() ) );
            grey.add( ( v == null ) ? NO_VALUE : v );
        }
        Collections.sort( grey );
        final String got = "Host " + counts( host ) + " no value " + host.missingCount() + "; clades "
                + ( tp.hasRankLegend() ? clades + "no value " + tp.rankLegendMissingForTest() : "none" ) + "; greyed "
                + grey.toString().replace( NO_VALUE, "no value" );
        if ( !want.equals( got ) ) {
            fail( ok, "the joint fixture, " + what + ": " + want + ", got " + got );
        }
    }

    private static void genusBars( final TreePanel tp ) {
        tp.setCladeLevels( Collections.singletonList( new CladeLevel.Spec( "genus", CLADE_LABEL_ANGLE.VERTICAL ) ),
                           TreePanel.CLADE_VIS.BARS, true, TaxonSource.TREE );
        tp.setEdited( true );
    }

    /** The subtree view of a collapsed clade: its tips are tips, with their genes, and nothing is greyed; back on the
     *  whole tree the clade is as collapsed as it was. */
    private static void viewOfACollapsedClade( final boolean[] ok, final MainFrame mf, final TreePanel tp ) {
        final PhylogenyNode clade = tp.getPhylogeny().getFirstExternalNode().getParent(); // two tips
        tp.setGeneLabelMode( GeneTrack.LabelMode.LEGEND );
        final int open = genesDrawn( mf, tp );
        tp.runNodeMenuEntry( NodeMenuEntry.COLLAPSE_UNCOLLAPSE, clade );
        final BufferedImage before = paint( mf, tp );
        final int folded = genesDrawn( mf, tp );
        tp.runNodeMenuEntry( NodeMenuEntry.SUBTREE, clade );
        if ( ( folded >= open ) || ( genesDrawn( mf, tp ) != ( open - folded ) ) ) {
            fail( ok, "the view of the collapsed clade draws the genes of its tips, got " + genesDrawn( mf, tp ) + " ("
                    + open + " open, " + folded + " collapsed)" );
        }
        greyed( ok, "the view of a collapsed clade", mf, tp );
        tp.superTree();
        mf.showWhole();
        if ( !clade.isCollapse() || !clade.getChildNode( 0 ).isCollapse() || ( genesDrawn( mf, tp ) != folded )
                || !same( before, paint( mf, tp ) ) ) {
            fail( ok, "back on the whole tree the clade is collapsed as it was" );
        }
    }

    private static int genesDrawn( final MainFrame mf, final TreePanel tp ) {
        paint( mf, tp );
        return tp.genesDrawnForTest();
    }

    private static boolean same( final BufferedImage a, final BufferedImage b ) {
        if ( ( a.getWidth() != b.getWidth() ) || ( a.getHeight() != b.getHeight() ) ) {
            return false;
        }
        for( int x = 0; x < a.getWidth(); ++x ) {
            for( int y = 0; y < a.getHeight(); ++y ) {
                if ( a.getRGB( x, y ) != b.getRGB( x, y ) ) {
                    return false;
                }
            }
        }
        return true;
    }

    private static void gradientAndOneClade( final boolean[] ok, final MainFrame mf, final TreePanel tp ) {
        // a field only B carries: with B collapsed its legend stays, its one row greyed; "no value" is not (X lacks it)
        tp.setColorByPropertyRef( "lab:only" );
        toggle( tp, "B" );
        greyed( ok, "a field of B alone, B collapsed", mf, tp, "Yes" );
        toggle( tp, "B" );
        // everything without a value collapsed: now the "no value" row is the greyed one
        for( final String n : new String[] { "X", "G", "Z" } ) {
            toggle( tp, n );
        }
        greyed( ok, "a field of B alone, X, G and Z collapsed", mf, tp, NO_VALUE );
        for( final String n : new String[] { "X", "G", "Z" } ) {
            toggle( tp, n );
        }
        // a gradient has no rows to grey but its "no value" one
        tp.setColorByPropertyRef( "lab:g" );
        if ( !tp.getPropertyColorScheme().isGradient() ) {
            fail( ok, "precondition: lab:g is a gradient" );
        }
        toggle( tp, "Y" );
        greyed( ok, "a gradient, Y collapsed", mf, tp );
        toggle( tp, "Z" );
        greyed( ok, "a gradient, the tips without a value collapsed", mf, tp, NO_VALUE );
    }

    private static void exportAndOverlap( final boolean[] ok, final MainFrame mf, final TreePanel tp ) throws Exception {
        tp.setColorByPropertyRef( "lab:host" );
        tp.setSizeByPropertyRef( "lab:load" );
        toggle( tp, "Y" );
        greyed( ok, "two legends, Y collapsed", mf, tp, "Human", "Pig" );
        // a real export draws its legends elsewhere, and the hover on screen is not moved by it
        final List<Rectangle> before = new ArrayList<>( tp.greyedLegendRowsForTest() );
        final File out = File.createTempFile( "collapse-numbers", ".png" );
        try {
            AptxUtil.writePhylogenyToGraphicsFileAtSize( out.getAbsolutePath(), tp, GraphicsExportType.PNG, tp.getOptions(),
                                                         new ExportSizeSpec( ExportSizeSpec.Unit.MILLIMETERS, 120, 100, 72 ) );
        }
        finally {
            out.delete();
        }
        if ( !before.equals( tp.greyedLegendRowsForTest() ) ) {
            fail( ok, "an export leaves the greyed rows on screen where they were: " + before + ", got "
                    + tp.greyedLegendRowsForTest() );
        }
        // the Size-by legend dragged onto the Color-by one hides its greyed rows: hovering it says nothing of them
        paint( mf, tp );
        final Rectangle size = tp.getSizeLegendBounds();
        final Rectangle color = tp.getPropertyLegendBounds();
        tp.startLegendDrag( at( tp, size.x + 5, size.y + 5 ) );
        tp.dragLegend( at( tp, color.x + 5, color.y + 5 ) );
        tp.endLegendDrag();
        paint( mf, tp );
        if ( !tp.getSizeLegendBounds().getLocation().equals( color.getLocation() ) ) {
            fail( ok, "precondition: the Size-by legend lies on the Color-by legend, " + tp.getSizeLegendBounds() );
        }
        if ( !tp.greyedLegendRowsForTest().isEmpty() ) {
            fail( ok, "a greyed row under another legend has no hover text, got " + tp.greyedLegendRowsForTest() );
        }
    }

    private static void domainRows( final boolean[] ok, final MainFrame mf, final TreePanel tp ) {
        tp.getControlPanel().setShowDomainArchitecturesForTest( true );
        tp.getOptions().setDomainLabelMode( Options.DOMAIN_LABEL_MODE.LEGEND );
        greyed( ok, "domains, nothing collapsed", mf, tp );
        if ( tp.getDomainLegendBoundsForTest() == null ) {
            fail( ok, "precondition: the domain legend is drawn" );
            return;
        }
        toggle( tp, "B" ); // Kin is in X too, SH2 in B alone
        greyed( ok, "domains, B collapsed", mf, tp, NO_VALUE );
        inside( ok, "domains, B collapsed", tp, tp.getDomainLegendBoundsForTest(), 2 );
        toggle( tp, "X" );
        greyed( ok, "domains, X and B collapsed", mf, tp, NO_VALUE, NO_VALUE );
        toggle( tp, "G" ); // no box is drawn any more: the legend stays, all greyed
        greyed( ok, "domains, X, B and G collapsed", mf, tp, NO_VALUE, NO_VALUE, NO_VALUE );
    }

    private static void geneRows( final boolean[] ok, final MainFrame mf, final TreePanel tp ) {
        tp.setGeneLabelMode( GeneTrack.LabelMode.LEGEND );
        greyed( ok, "genes, nothing collapsed", mf, tp );
        if ( tp.geneLegendBoundsForTest() == null ) {
            fail( ok, "precondition: the gene legend is drawn" );
            return;
        }
        final List<String> whole = tp.geneLegendRowsForTest();
        int one = 0;
        int two = 0;
        int parts = 0;
        for( final PhylogenyNode n : tp.getPhylogeny().getRoot().getDescendants() ) {
            if ( n.isExternal() ) {
                continue;
            }
            ++parts;
            tp.collapse( n );
            paint( mf, tp );
            if ( !whole.equals( tp.geneLegendRowsForTest() ) ) {
                fail( ok, "genes: a clade collapsed, the rows and their counts stay: " + whole + ", got "
                        + tp.geneLegendRowsForTest() );
            }
            one = Math.max( one, tp.greyedLegendRowsForTest().size() );
        }
        paint( mf, tp );
        two = tp.greyedLegendRowsForTest().size();
        if ( parts < 1 ) {
            fail( ok, "precondition: the demo has clades to collapse" );
        }
        // every genome is inside a collapsed clade, or a tip straight under the root
        int open = 0;
        for( final PhylogenyNode n : tp.getPhylogeny().getRoot().getDescendants() ) {
            open += n.isExternal() ? 1 : 0;
        }
        if ( ( open == 0 ) && ( two != whole.size() ) ) {
            fail( ok, "genes: every genome hidden, all " + whole.size() + " rows are greyed, got " + two );
        }
        if ( ( two < one ) || ( two < 1 ) ) {
            fail( ok, "genes: rows are greyed as their genomes are hidden, got " + one + " then " + two );
        }
        inside( ok, "genes", tp, tp.geneLegendBoundsForTest(), -1 );
    }

    private static void inside( final boolean[] ok, final String what, final TreePanel tp, final Rectangle box, final int row ) {
        for( final Rectangle r : tp.greyedLegendRowsForTest() ) {
            if ( ( box == null ) || !box.contains( r ) ) {
                fail( ok, what + ": the greyed row " + r + " is in its legend " + box );
            }
            else if ( ( row > 0 ) && ( ( ( r.y - box.y ) / r.height ) != row ) ) {
                fail( ok, what + ": the greyed row is row " + row + ", got " + ( ( r.y - box.y ) / r.height ) );
            }
        }
    }

    private static final String NO_VALUE = "(no value)";

    /** The rows greyed by a screen paint are {@code want}'s, and hovering each says why; NO_VALUE stands for a row no
     *  value is clicked through. */
    private static void greyed( final boolean[] ok, final String what, final MainFrame mf, final TreePanel tp,
                                final String... want ) {
        paint( mf, tp );
        final List<String> got = new ArrayList<>();
        final Set<String> hover = new TreeSet<>();
        for( final Rectangle r : tp.greyedLegendRowsForTest() ) {
            final MouseEvent e = at( tp, (int) r.getCenterX(), (int) r.getCenterY() );
            final String v = tp.legendValueAtForTest( e );
            got.add( ( v == null ) ? NO_VALUE : v );
            hover.add( String.valueOf( tp.getToolTipText( e ) ) );
        }
        if ( !Arrays.asList( want ).equals( got ) ) {
            fail( ok, what + ": greyed are " + Arrays.toString( want ) + ", got " + got );
        }
        if ( ( want.length > 0 ) && !hover.equals( Collections.singleton( "Only in collapsed clades" ) ) ) {
            fail( ok, what + ": hovering a greyed row says why, got " + hover );
        }
        // a row that is not greyed says nothing
        if ( ( want.length == 0 ) && ( tp.getPropertyLegendBounds() != null ) && !tp.legendRowLabelsForTest().isEmpty() ) {
            final Rectangle b = tp.getPropertyLegendBounds();
            final String tip = tp.getToolTipText( at( tp, b.x + 12, tp.legendFirstRowCenterYForTest() ) );
            if ( tip != null ) {
                fail( ok, what + ": no hover text on a row that is not greyed, got " + tip );
            }
        }
    }

    // ---- fixtures --------------------------------------------------------------------------------------------------

    private static int mix( final int from, final int to ) {
        return (int) Math.round( from + ( 0.65 * ( to - from ) ) );
    }

    private static boolean near( final Color a, final Color b ) {
        return ( Math.abs( a.getRed() - b.getRed() ) <= 2 ) && ( Math.abs( a.getGreen() - b.getGreen() ) <= 2 )
                && ( Math.abs( a.getBlue() - b.getBlue() ) <= 2 );
    }

    private static int count( final BufferedImage img, final Color c ) {
        int n = 0;
        for( int x = 0; x < img.getWidth(); ++x ) {
            for( int y = 0; y < img.getHeight(); ++y ) {
                n += near( c, new Color( img.getRGB( x, y ) ) ) ? 1 : 0;
            }
        }
        return n;
    }

    private static MouseEvent at( final TreePanel tp, final int x, final int y ) {
        return new MouseEvent( tp, MouseEvent.MOUSE_MOVED, System.currentTimeMillis(), 0, x, y, 0, false );
    }

    /** Folds or unfolds; by way of root left where the layout itself refuses to (unrooted). */
    private static void fold( final TreePanel tp, final LayoutIcon.Kind kind, final String name ) {
        tp.getControlPanel().getLayoutButton( LayoutIcon.Kind.ROOT_LEFT ).doClick();
        toggle( tp, name );
        tp.getControlPanel().getLayoutButton( kind ).doClick();
    }

    private static void toggle( final TreePanel tp, final String name ) {
        final PhylogenyNode n = named( tp, name );
        final boolean was = n.isCollapse();
        tp.runNodeMenuEntry( NodeMenuEntry.COLLAPSE_UNCOLLAPSE, n );
        if ( n.isCollapse() == was ) {
            throw new IllegalStateException( name + " was not folded or unfolded" );
        }
    }

    private static PhylogenyNode named( final TreePanel tp, final String name ) {
        for( final PhylogenyNodeIterator it = tp.getPhylogeny().iteratorPreorder(); it.hasNext(); ) {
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

    private static void withTree( final boolean[] ok, final String tree, final Body body ) throws Exception {
        final File f = File.createTempFile( "collapse-numbers", ".xml" );
        final MainFrame[] mf = { null };
        try {
            Files.write( f.toPath(), tree.getBytes( StandardCharsets.UTF_8 ) );
            final Phylogeny phy = FigureRenderer.readTrees( f )[ 0 ];
            SwingUtilities.invokeAndWait( () -> {
                MainFrame.setRenderingOnly( true );
                mf[ 0 ] = MainFrameApplication.createInstance( new Phylogeny[] { phy }, new Configuration(), "numbers" );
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

    private static BufferedImage paint( final MainFrame mf, final TreePanel tp ) {
        mf.showWhole();
        return paint( tp );
    }

    private static BufferedImage paint( final TreePanel tp ) {
        final BufferedImage img = new BufferedImage( Math.max( 1, tp.getWidth() ), Math.max( 1, tp.getHeight() ),
                                                     BufferedImage.TYPE_INT_RGB );
        final Graphics2D g = img.createGraphics();
        tp.printAll( g );
        g.dispose();
        return img;
    }

    private static String small( final String inside ) {
        return "<?xml version=\"1.0\" encoding=\"UTF-8\"?>\n<phyloxml xmlns=\"http://www.phyloxml.org\"><phylogeny rooted=\"true\">"
                + "<clade><name>root</name>\n" + inside + "</clade></phylogeny></phyloxml>\n";
    }

    private static String genus( final String name ) {
        return ( name == null ) ? "" : "<taxonomy><scientific_name>" + name + "</scientific_name><rank>genus</rank></taxonomy>";
    }

    private static String genusTip( final String name, final String genus, final String field ) {
        return "<clade><name>" + name + "</name>" + genus( genus ) + prop( "lab:genus", field ) + "</clade>\n";
    }

    private static String hostTip( final String name, final String genus, final String host ) {
        return "<clade><name>" + name + "</name>" + genus( genus ) + ( ( host == null ) ? "" : prop( "lab:host", host ) )
                + "</clade>\n";
    }

    private static String pie( final String clade, final String state, final String... tips ) {
        return with( clade, prop( "beast:location", state ), tips );
    }

    private static String ranked( final String clade, final String genus, final String species, final String... tips ) {
        return with( clade, prop( "ncbi:genus", genus ) + prop( "ncbi:species", species ), tips );
    }

    /** A clade whose tips, and for a pie whose root, carry {@code props}. */
    private static String with( final String clade, final String props, final String... tips ) {
        final StringBuilder sb = new StringBuilder();
        for( final String t : tips ) {
            sb.append( "<clade><name>" + t + "</name><branch_length>1</branch_length>" + props + "</clade>\n" );
        }
        return "<clade><name>" + clade + "</name><branch_length>1</branch_length>"
                + ( props.contains( "beast:" ) ? props : "" ) + sb + "</clade>\n";
    }

    private static String clade( final String name, final String inside ) {
        return "<clade><name>" + name + "</name><branch_length>1</branch_length>" + inside + "</clade>\n";
    }

    private static String tips( final String prefix, final int from, final int to, final int year, final int load,
                                final String genus, final String host, final String location, final String seq,
                                final String... domains ) {
        final StringBuilder sb = new StringBuilder();
        for( int i = from; i <= to; ++i ) {
            sb.append( "<clade><name>" + prefix + i + "</name><branch_length>1</branch_length><sequence><mol_seq is_aligned=\"true\">"
                    + seq + "</mol_seq>" );
            if ( domains.length > 0 ) {
                sb.append( "<domain_architecture length=\"300\">" );
                for( int d = 0; d < domains.length; ++d ) {
                    sb.append( "<domain from=\"" + ( 10 + ( d * 120 ) ) + "\" to=\"" + ( 100 + ( d * 120 ) )
                            + "\" confidence=\"1.0E-9\">" + domains[ d ] + "</domain>" );
                }
                sb.append( "</domain_architecture>" );
            }
            sb.append( "</sequence>" + ( ( genus == null ) ? "" : prop( "ncbi:genus", genus ) ) + prop( "lab:host", host )
                    + number( "lab:year", year + i ) + number( "lab:load", load + i )
                    + ( "b".equals( prefix ) ? prop( "lab:only", "yes" ) : "" )
                    + ( "c".equals( prefix ) ? "" : number( "lab:g", load + i + 0.5 ) ) + prop( "beast:location", location )
                    + "</clade>\n" );
        }
        return sb.toString();
    }

    private static String number( final String ref, final Number value ) {
        return "<property ref=\"" + ref + "\" datatype=\"xsd:decimal\" applies_to=\"node\">" + value + "</property>";
    }

    private static String prop( final String ref, final String value ) {
        return "<property ref=\"" + ref + "\" datatype=\"xsd:string\" applies_to=\"node\">" + value + "</property>";
    }

    private static void fail( final boolean[] ok, final String message ) {
        ok[ 0 ] = false;
        System.out.println( "  [CollapseNumbersTest] " + message );
    }

    private CollapseNumbersTest() {
        // not instantiable
    }
}
