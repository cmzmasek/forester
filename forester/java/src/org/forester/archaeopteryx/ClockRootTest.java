// Archaeopteryx: tests of the best clock root.
//
// This library is free software; you can redistribute it and/or
// modify it under the terms of the GNU Lesser General Public
// License as published by the Free Software Foundation; either
// version 2.1 of the License, or (at your option) any later version.

package org.forester.archaeopteryx;

import java.awt.GraphicsEnvironment;
import java.io.File;
import java.util.ArrayList;
import java.util.Collections;
import java.util.List;

import javax.swing.SwingUtilities;

import org.forester.phylogeny.Phylogeny;
import org.forester.phylogeny.PhylogenyNode;
import org.forester.phylogeny.iterators.PhylogenyNodeIterator;

/**
 * {@link ClockRoot} and Tools &gt; Best Clock Root. The planted trees are Archaeopteryx.js's ({@code test/clock_test.js}),
 * each built so that the answer is known before the code is asked; {@link #bruteForce} re-roots for real at a grid of
 * positions on every branch and reads the fit off the clock plot, using none of the search's arithmetic;
 * {@link #jointNumbers} holds what Archaeopteryx.js (54f2396) answers on the same files.
 */
public final class ClockRootTest {

    public static void main( final String[] args ) {
        System.out.println( test() ? "ClockRootTest: OK." : "ClockRootTest: FAILED." );
    }

    public static boolean test() {
        boolean ok = true;
        try {
            ok &= planted();
            ok &= flatBranch();
            ok &= ties();
            ok &= ages();
            ok &= noRise();
            ok &= refusals();
            ok &= bruteForce();
            ok &= howeverRooted();
            ok &= jointNumbers();
            ok &= provenance();
            if ( !GraphicsEnvironment.isHeadless() ) {
                ok &= menu();
                ok &= answersThatMoveNothing();
                ok &= greyed();
            }
        }
        catch ( final Exception e ) {
            e.printStackTrace();
            return false;
        }
        return ok;
    }

    // ---- fixtures (Archaeopteryx.js's) -----------------------------------------------------------------------------

    private static String dated( final String newick ) {
        return "#NEXUS\nBegin trees;\ntree T = [&R] " + newick + "\nEnd;\n";
    }

    /** Unrooted: A --0.005-- X --0.015-- B, X --0.015-- Y, Y --0.02-- C, Y --0.03-- D; at 0.005 from X along X--Y
     *  every tip sits exactly 0.01 per year from that point. The file roots it 0.002 along A's branch. */
    private static final String PLANTED  = dated( "(A[&num_date=2001]:0.002,(B[&num_date=2002]:0.015,"
            + "(C[&num_date=2003]:0.02,D[&num_date=2004]:0.03)Y:0.015)X:0.003);" );
    /** Two sampling dates with one clade each, the tips' own branches zero: the one branch with a length is flat. */
    private static final String FLAT     = dated( "((A[&num_date=2000]:0,B[&num_date=2000]:0)X:0.05,"
            + "(C[&num_date=2010]:0,D[&num_date=2010]:0)Y:0.05);" );
    /** Two sampling dates with one PAIR each: the residual is zero at many places at once. */
    private static final String TIED     = dated( "((A[&num_date=2000]:0.01,B[&num_date=2000]:0.01)X:0.05,"
            + "(C[&num_date=2010]:0.02,D[&num_date=2010]:0.02)Y:0.05);" );
    /** The same tree as {@link #TIED}, rooted somewhere else entirely. */
    private static final String TIED_2   = dated( "(C[&num_date=2010]:0.01,(D[&num_date=2010]:0.02,"
            + "(A[&num_date=2000]:0.01,B[&num_date=2000]:0.01)X:0.10)Y:0.01);" );
    /** Three old tips far apart and one new tip close in (a multifurcating root): nothing rises. */
    private static final String NO_RISE  = dated( "(A1[&num_date=2000]:1.0,A2[&num_date=2000]:1.0,"
            + "A3[&num_date=2000]:1.0,C[&num_date=2010]:0.001);" );
    private static final String FIVE     = dated( "((A[&num_date=2000]:0.01,B[&num_date=2001]:0.03)X:0.005,"
            + "(C[&num_date=2002]:0.02,D[&num_date=2003]:0.06,E[&num_date=2004]:0.04)Y:0.01);" );
    private static final String STEM     = dated( "(((A[&num_date=2000]:0.10,B[&num_date=2001]:0.10)X:0.001,"
            + "(C[&num_date=2008]:0.02,D[&num_date=2009]:0.02)Y:0.09)Z:0.3);" );
    private static final String ALL_ZERO = dated( "((A[&num_date=2000]:0,B[&num_date=2001]:0)X:0,"
            + "(C[&num_date=2002]:0,D[&num_date=2003]:0)Y:0);" );

    /** A tree from its text, read the way File > Open reads a Nexus file. */
    private static Phylogeny parse( final String text ) throws Exception {
        final File f = File.createTempFile( "clock_root_test", ".nex" );
        f.deleteOnExit();
        java.nio.file.Files.writeString( f.toPath(), text );
        final Phylogeny[] phys = FigureRenderer.readTrees( f );
        return phys[ 0 ];
    }

    private static ClockRoot.Result search( final Phylogeny p ) {
        return ClockRoot.search( p, BranchLengthLayout.TimeLengths.onScreen( p ) );
    }

    private static ClockPlot.Fit fit( final Phylogeny p ) {
        final ClockPlot.Data d = ClockPlot.data( p, BranchLengthLayout.TimeLengths.onScreen( p ), null );
        return ( d == null ) ? null : d._fit;
    }

    /** The residual sum of squares of the plot's own line, from its points. */
    private static double rss( final Phylogeny p ) {
        final ClockPlot.Data d = ClockPlot.data( p, BranchLengthLayout.TimeLengths.onScreen( p ), null );
        double sum = 0;
        for( final ClockPlot.Point pt : d._points ) {
            if ( pt._tip ) {
                sum += pt._residual.doubleValue() * pt._residual.doubleValue();
            }
        }
        return sum;
    }

    private static boolean close( final double a, final double b, final double eps ) {
        return Math.abs( a - b ) <= eps;
    }

    private static boolean fail( final String m ) {
        return TestFail.here( m );
    }

    private static void reRoot( final Phylogeny p, final PhylogenyNode n, final double distance ) {
        p.reRoot( n, distance );
        p.recalculateNumberOfExternalDescendants( true );
    }

    // ---- the search ------------------------------------------------------------------------------------------------

    private static boolean planted() throws Exception {
        final Phylogeny t = parse( PLANTED );
        final ClockRoot.Result b = search( t );
        if ( !b.ok() ) {
            return fail( "the planted clock was refused: " + b._reason );
        }
        if ( !"Y".equals( b._node.getName() ) || !close( b._distance, 0.010, 1e-9 ) ) {
            return fail( "the planted clock: the branch above Y, 0.010 from Y: " + b._node.getName() + " " + b._distance );
        }
        if ( !close( b._line._rate, 0.01, 1e-9 ) || ( b._line._r2 == null ) || !close( b._line._r2, 1, 1e-9 ) || !( b._line._rss < 1e-15 )
                || ( b._line._rss < 0 ) || ( b._tips != 4 ) ) {
            return fail( "the planted clock: rate 0.01, R2 1, no residual, 4 tips: " + b._line._rate + " " + b._line._r2 + " " + b._line._rss );
        }
        // the file's own root: A 0.002, B 0.018, C 0.038, D 0.048 -> Sxy 0.079, Sxx 5, Syy 0.001267
        if ( b._already_best || !close( b._current._rate, 0.0158, 1e-12 ) || !close( b._current._rss, 0.001267 - ( 0.079 * 0.079 / 5 ), 1e-12 ) ) {
            return fail( "the planted clock: the file roots it elsewhere, rate 0.0158: " + b._already_best + " " + b._current._rate + " " + b._current._rss );
        }
        // and there it stays: re-rooting at the answer and asking again
        reRoot( t, b._node, b._distance );
        final ClockRoot.Result again = search( t );
        if ( !again.ok() || !again._already_best ) {
            return fail( "the planted clock: asked again at the answer: " + again._reason + " " + again._already_best );
        }
        final ClockPlot.Fit f = fit( t );
        if ( ( f == null ) || !close( f._rate, 0.01, 1e-9 ) || !close( f._r2, 1, 1e-9 ) ) {
            return fail( "the planted clock: the plot after the re-root" );
        }
        return true;
    }

    private static boolean flatBranch() throws Exception {
        final ClockRoot.Result b = search( parse( FLAT ) );
        if ( !b.ok() ) {
            return fail( "the flat branch was refused: " + b._reason );
        }
        // the two halves either side of the file's root are ONE branch, measured from the first child's end: 0.10
        // long, the rate positive for s < 0.05, so s = 0.025, where the rate is 0.005
        if ( !"X".equals( b._node.getName() ) || !close( b._distance, 0.025, 1e-9 ) || !close( b._line._rate, 0.005, 1e-9 )
                || !( b._line._rss < 1e-15 ) ) {
            return fail( "the flat branch: the middle of its rising part: " + b._node.getName() + " " + b._distance + " " + b._line._rate );
        }
        // Flat in awkward numbers too, where the sums do not cancel to an exact zero: three tips against two, the one
        // branch l long -- the rate is positive on its first half, so the answer is a quarter along, rate (l / 2) / years
        final double[][] awkward = { { 0.0137, 0.0291, 2000.3, 2010.7 }, { 0.0071, 0.0613, 1999.9, 2003.2 }, { 0.1234567, 0.0000321, 2001.1, 2019.7 },
                { 0.031, 0.007, 2011.13, 2012.77 }, { 0.00091, 0.00173, 1987.4, 2021.9 } };
        for( final double[] w : awkward ) {
            final ClockRoot.Result a = search( parse( dated( "((A[&num_date=" + w[ 2 ] + "]:0,B[&num_date=" + w[ 2 ] + "]:0,E[&num_date=" + w[ 2 ]
                    + "]:0)X:" + w[ 0 ] + ",(C[&num_date=" + w[ 3 ] + "]:0,D[&num_date=" + w[ 3 ] + "]:0)Y:" + w[ 1 ] + ");" ) ) );
            final double l = w[ 0 ] + w[ 1 ];
            if ( !a.ok() || !"X".equals( a._node.getName() ) || !close( a._distance, l / 4, 1e-9 * l )
                    || !close( a._line._rate, ( l / 2 ) / ( w[ 3 ] - w[ 2 ] ), 1e-9 * l ) ) {
                return fail( "a flat branch of " + l + ": a quarter along: " + ( a.ok() ? a._node.getName() + " " + a._distance : a._reason.toString() ) );
            }
        }
        // The same tree rooted where its line FALLS exactly (A, B at 0.08; C, D at 0.02): that root fits as well as
        // any, and is not a clock root -- it must not be called the best one already.
        final ClockRoot.Result f = search( parse( FLAT.replace( "X:0.05", "X:0.08" ).replace( "Y:0.05", "Y:0.02" ) ) );
        if ( !f.ok() || !close( f._current._rate, -0.006, 1e-12 ) || !( f._current._rss < 1e-15 ) ) {
            return fail( "the flat branch from its falling end: the file's own line falls exactly" );
        }
        if ( f._already_best || !"X".equals( f._node.getName() ) || !close( f._distance, 0.025, 1e-9 ) ) {
            return fail( "a root where the line falls is never the best one already: " + f._already_best + " " + f._distance );
        }
        return true;
    }

    /** The planted clock with its dates as AGES (2010 less the year, in mya): time runs the other way, the answer is
     *  the same place and the same rate. */
    private static boolean ages() throws Exception {
        final Phylogeny t = parse( PLANTED );
        for( final PhylogenyNode tip : t.getExternalNodes() ) {
            final java.math.BigDecimal year = tip.getNodeData().getDate().getValue();
            tip.getNodeData().setDate( new org.forester.phylogeny.data.Date( "", new java.math.BigDecimal( "2010" ).subtract( year ), null, null, "mya" ) );
        }
        final ClockPlot.Data d = ClockPlot.data( t, BranchLengthLayout.TimeLengths.onScreen( t ), null );
        if ( ( d == null ) || d._forward || ( d._kind != ClockPlot.Kind.ROOT_TO_TIP ) ) {
            return fail( "ages: a root-to-tip plot whose dates run backward" );
        }
        final ClockRoot.Result b = search( t );
        if ( !b.ok() || !"Y".equals( b._node.getName() ) || !close( b._distance, 0.010, 1e-9 ) || !close( b._line._rate, 0.01, 1e-9 )
                || !close( b._current._rate, 0.0158, 1e-12 ) ) {
            return fail( "ages: the same place, the same rate: " + ( b.ok() ? b._node.getName() + " " + b._distance + " " + b._line._rate : b._reason.toString() ) );
        }
        return true;
    }

    private static boolean ties() throws Exception {
        for( final String text : new String[] { TIED, TIED_2 } ) {
            final ClockRoot.Result b = search( parse( text ) );
            // the side with the fewest tips, then the first and last tip name: the root at X, the junction of A and
            // B, reported as the branch above A at its full 0.01 length
            if ( !b.ok() || !"A".equals( b._node.getName() ) || !close( b._distance, 0.01, 1e-9 ) ) {
                return fail( "tied places: the fewest tips, then the first name, however the file is rooted: "
                        + ( b.ok() ? b._node.getName() + " " + b._distance : b._reason.toString() ) );
            }
            if ( !close( b._line._rate, 0.011, 1e-9 ) || !( b._line._rss < 1e-15 ) ) {
                return fail( "tied places: the line through both dates: " + b._line._rate + " " + b._line._rss );
            }
        }
        return true;
    }

    private static boolean noRise() throws Exception {
        final Phylogeny t = parse( NO_RISE );
        final String before = t.toNewHampshire();
        final ClockRoot.Result b = search( t );
        if ( b.ok() || ( b._reason != ClockRoot.Reason.RATE ) || ( b._node != null ) ) {
            return fail( "a tree where nothing rises: " + b._reason );
        }
        if ( ( b._current == null ) || !( b._current._rate < 0 ) || ( b._tips != 4 ) ) {
            return fail( "a tree where nothing rises: its own root falls" );
        }
        if ( !before.equals( t.toNewHampshire() ) ) {
            return fail( "the search changed the tree" );
        }
        return true;
    }

    private static boolean refusals() throws Exception {
        final ClockRoot.Result neg = search( parse( FIVE.replace( "B[&num_date=2001]:0.03", "B[&num_date=2001]:-0.03" ) ) );
        if ( neg.ok() || ( neg._reason != ClockRoot.Reason.NEGATIVE ) ) {
            return fail( "a negative branch length: " + neg._reason );
        }
        if ( !search( parse( FIVE ) ).ok() ) {
            return fail( "the same tree with that length positive is searched" );
        }
        // a tree whose ancestors are dated states its own root: no search
        final ClockRoot.Result k = search( parse( "#NEXUS\nBegin trees;\ntree T = [&R] ((A[&rate=0.01,height=0]:2,B[&rate=0.01,height=1]:1)"
                + "[&rate=0.01,height=2]:1,C[&rate=0.01,height=0]:3)[&rate=0.01,height=3];\nEnd;\n" ) );
        if ( k.ok() || ( k._reason != ClockRoot.Reason.KIND ) ) {
            return fail( "a tree with dated ancestors: " + k._reason );
        }
        final ClockRoot.Result p = search( parse( dated( "((A:1,B:2):1,(C:1,D:3):2);" ) ) );
        if ( p.ok() || ( p._reason != ClockRoot.Reason.KIND ) ) {
            return fail( "a tree with no dates at all: " + p._reason );
        }
        if ( search( null ).ok() || ( search( null )._reason != ClockRoot.Reason.KIND ) ) {
            return fail( "no tree" );
        }
        final ClockRoot.Result st = search( parse( STEM ) );
        if ( st.ok() || ( st._reason != ClockRoot.Reason.STEM ) ) {
            return fail( "a tree whose root is a stem: " + st._reason );
        }
        if ( !search( parse( STEM.replace( "(((", "((" ).replace( ")Z:0.3);", ");" ) ) ).ok() ) {
            return fail( "the same tree without its stem is searched" );
        }
        final ClockRoot.Result fl = search( parse( ALL_ZERO ) );
        if ( fl.ok() || ( fl._reason != ClockRoot.Reason.LENGTHS ) ) {
            return fail( "a tree whose branches are all zero: " + fl._reason );
        }
        // each reason has its sentence, and no two the same (the wording of Archaeopteryx.js)
        final java.util.Set<String> notes = new java.util.HashSet<String>();
        for( final ClockRoot.Reason r : ClockRoot.Reason.values() ) {
            notes.add( r._note );
        }
        if ( ( notes.size() != 5 ) || notes.contains( ClockRoot.ALREADY_BEST )
                || !ClockRoot.Reason.RATE._note.equals( "Wherever the line fits this tree best, the divergence does not grow with time, so there is no clock root to move to." )
                || !ClockRoot.ALREADY_BEST.equals( "This is already the best root for the clock plot's line." ) ) {
            return fail( "the sentences" );
        }
        return true;
    }

    private static List<PhylogenyNode> preorder( final Phylogeny p ) {
        final List<PhylogenyNode> l = new ArrayList<PhylogenyNode>();
        for( final PhylogenyNodeIterator it = p.iteratorPreorder(); it.hasNext(); ) {
            l.add( it.next() );
        }
        return l;
    }

    /** The independent check: re-root FOR REAL at 41 positions on every branch, read the fit off the clock plot, and
     *  see that no branch whose OWN best point rises beats the answer -- and that re-rooting at the answer gives the
     *  fit the search promised. */
    private static boolean bruteForce() throws Exception {
        final String[] trees = { FIVE, PLANTED, FLAT, TIED, read( "forester/demo/best-clock-root.xml" ) };
        for( int ti = 0; ti < trees.length; ++ti ) {
            final ClockRoot.Result b = search( open( trees[ ti ] ) );
            if ( !b.ok() ) {
                return fail( "brute force: tree " + ti + " refused: " + b._reason );
            }
            final Phylogeny at = open( trees[ ti ] );
            final ClockRoot.Result pick = search( at );
            reRoot( at, pick._node, pick._distance );
            final ClockPlot.Fit got = fit( at );
            final double got_rss = rss( at );
            if ( ( got == null ) || !close( got._rate, b._line._rate, 1e-9 ) || !close( got._r2, b._line._r2, 1e-9 )
                    || ( Math.abs( got_rss - b._line._rss ) > ( ( 1e-6 * b._line._rss ) + 1e-15 ) ) ) {
                return fail( "brute force: tree " + ti + ": the re-root does not match the promise: " + got._rate + " " + got._r2 + " "
                        + got_rss + " against " + b._line._rate + " " + b._line._r2 + " " + b._line._rss );
            }
            final int count = preorder( open( trees[ ti ] ) ).size();
            int branches = 0;
            int rising = 0;
            for( int ni = 1; ni < count; ++ni ) {
                double own_rss = Double.NaN;
                double own_rate = Double.NaN;
                for( int g = 0; g <= 40; ++g ) {
                    final Phylogeny t2 = open( trees[ ti ] );
                    final PhylogenyNode target = preorder( t2 ).get( ni );
                    final double l = target.getDistanceToParent();
                    if ( !( l > 0 ) ) {
                        break;
                    }
                    reRoot( t2, target, ( l * g ) / 40 );
                    final ClockPlot.Fit f = fit( t2 );
                    if ( f == null ) {
                        continue;
                    }
                    final double r = rss( t2 );
                    if ( Double.isNaN( own_rss ) || ( r < own_rss ) ) {
                        own_rss = r;
                        own_rate = f._rate;
                    }
                }
                if ( Double.isNaN( own_rss ) ) {
                    continue;
                }
                ++branches;
                if ( !( own_rate > 0 ) ) {
                    continue; // the branch is passed over, by the rule
                }
                ++rising;
                // the grid is coarse, so it may miss the exact minimum a little; a branch must not BEAT the answer
                if ( own_rss < ( ( b._line._rss * ( 1 - 1e-6 ) ) - 1e-15 ) ) {
                    return fail( "brute force: tree " + ti + ": the branch above node " + ni + " fits better where it rises: " + own_rss
                            + " against " + b._line._rss );
                }
            }
            // (the flat tree's one branch scores alike all along, so which of its points the grid calls best is noise)
            if ( ( branches < 1 ) || ( ( rising < 1 ) && ( trees[ ti ] != FLAT ) ) ) {
                return fail( "brute force: tree " + ti + ": branches were scanned, and some rise: " + branches + " " + rising );
            }
        }
        return true;
    }

    // ---- the same place however the tree is rooted ------------------------------------------------------------------

    private static PhylogenyNode tip( final String name, final double year, final double length ) {
        final PhylogenyNode n = new PhylogenyNode();
        n.setName( name );
        n.setDistanceToParent( length );
        n.getNodeData().setDate( new org.forester.phylogeny.data.Date( "", new java.math.BigDecimal( String.valueOf( year ) ), null, null, "year" ) );
        return n;
    }

    private static PhylogenyNode clade( final double length, final PhylogenyNode... kids ) {
        final PhylogenyNode n = new PhylogenyNode();
        n.setDistanceToParent( length );
        for( final PhylogenyNode k : kids ) {
            n.addAsChild( k );
        }
        return n;
    }

    private static Phylogeny tree( final PhylogenyNode root ) {
        final Phylogeny p = new Phylogeny();
        root.setDistanceToParent( org.forester.phylogeny.data.PhylogenyDataUtil.BRANCH_LENGTH_DEFAULT );
        p.setRoot( root );
        p.setRooted( true );
        p.externalNodesHaveChanged();
        p.recalculateNumberOfExternalDescendants( true );
        return p;
    }

    /** A clock-like clade of five tips, one of its nodes a trifurcation, each tip a little off the clock: the same
     *  shape, dates and lengths whatever the {@code prefix} of its names. {@code r} gives the lengths. */
    private static PhylogenyNode third( final String prefix, final double[] r ) {
        return clade( 0.004 + r[ 0 ],
                      clade( 0.002 + r[ 1 ], tip( prefix + "1", 2003, 0.003 + r[ 2 ] ), tip( prefix + "2", 2005, 0.005 + r[ 3 ] ),
                             tip( prefix + "3", 2008, 0.008 + r[ 4 ] ) ),
                      clade( 0.003 + r[ 5 ], tip( prefix + "4", 2006, 0.004 + r[ 6 ] ), tip( prefix + "5", 2009, 0.007 + r[ 7 ] ) ) );
    }

    /** The trees of {@link #howeverRooted}: {@code kind} 0 an ordinary tree of ten tips off a clock; 1 two clades
     *  sampled on two dates, each tip as far from its clade's top as every other (the line fits exactly at many places
     *  at once); 2 two identical clades and a single tip around one node, the clades alike but for their names (two places fit alike); 3 three
     *  identical clades around one node, which is then the best place itself: the END of three branches at once. */
    private static Phylogeny rootedHowever( final int kind, final int seed ) {
        final java.util.Random rnd = new java.util.Random( 977 + ( 31 * seed ) + kind );
        final double[] r = new double[ 12 ];
        for( int i = 0; i < r.length; ++i ) {
            r[ i ] = rnd.nextInt( 2000 ) * 1e-6;
        }
        if ( kind == 0 ) {
            return tree( clade( 0, third( "p", r ), clade( 0.001 + r[ 8 ], tip( "q1", 2001, 0.002 + r[ 9 ] ), tip( "q2", 2004, 0.006 + r[ 10 ] ),
                                                         clade( 0.002 + r[ 11 ], tip( "q3", 2007, 0.004 + r[ 3 ] ),
                                                                tip( "q4", 2010, 0.009 + r[ 5 ] ), tip( "q5", 2002, 0.001 + r[ 7 ] ) ) ) ) );
        }
        if ( kind == 1 ) {
            final double a = 0.004 + r[ 0 ], b = 0.003 + r[ 1 ], c = 0.006 + r[ 2 ], d = 0.002 + r[ 3 ];
            return tree( clade( 0,
                                clade( 0.02 + r[ 4 ], tip( "m" + ( seed % 3 ), 2000, a + b ), clade( a, tip( "k", 2000, b ), tip( "j", 2000, b ), tip( "n", 2000, b ) ),
                                       clade( b, tip( "h", 2000, a ), tip( "i", 2000, a ) ) ),
                                clade( 0.03 + r[ 5 ], clade( c, tip( "e", 2010, d ), tip( "f", 2010, d ) ), clade( d, tip( "g", 2010, c ), tip( "d", 2010, c ) ) ) ) );
        }
        if ( kind == 3 ) {
            final String[][] three = { { "a", "b", "c" }, { "c", "a", "b" }, { "b", "c", "a" } };
            return tree( clade( 0, third( three[ seed % 3 ][ 0 ], r ), third( three[ seed % 3 ][ 1 ], r ), third( three[ seed % 3 ][ 2 ], r ) ) );
        }
        // The single tip is little diverged for its date, which pulls the best root off the middle node and on to the
        // twins' own branches: one place on each, fitting alike (shown for a symmetric tree by the first-order change
        // of the sum of squares, and asserted in howeverRooted).
        final String[][] names = { { "a", "b" }, { "b", "a" } };
        final String[] of = names[ seed % 2 ];
        final PhylogenyNode single = tip( ( ( seed % 3 ) == 0 ) ? "A" : "z", 2009, 0.0005 );
        return ( seed < 3 ) ? tree( clade( 0, third( of[ 0 ], r ), third( of[ 1 ], r ), single ) )
                : tree( clade( 0, single, third( of[ 0 ], r ), third( of[ 1 ], r ) ) );
    }

    /** Each tip's distance from the root. */
    private static java.util.Map<String, Double> depths( final Phylogeny p ) {
        final java.util.Map<Long, Double> of = ClockPlot.rootToTipDistances( p );
        final java.util.Map<String, Double> by_name = new java.util.TreeMap<String, Double>();
        for( final PhylogenyNode n : preorder( p ) ) {
            if ( n.isExternal() ) {
                by_name.put( n.getName(), of.get( n.getId() ) );
            }
        }
        return by_name;
    }

    /** The place the search answers with, as each tip's distance from it; null where it has no answer. */
    private static java.util.Map<String, Double> place( final Phylogeny p ) {
        final ClockRoot.Result b = search( p );
        if ( !b.ok() ) {
            return null;
        }
        reRoot( p, b._node, b._distance );
        return depths( p );
    }

    /** The answer is a place on the UNROOTED tree: the same one from every rooting of it -- also where several places
     *  fit alike, which is what the tie rule (the side's tip count, then its first and last tip name) is for. Each
     *  tree is re-rooted for real on every one of its branches and asked again. */
    private static boolean howeverRooted() {
        final int[] asked = new int[ 4 ];
        for( int kind = 0; kind < 4; ++kind ) {
            for( int seed = 0; seed < 6; ++seed ) {
                final java.util.Map<String, Double> first = place( rootedHowever( kind, seed ) );
                if ( ( first == null ) || ( first.size() != ( ( kind == 2 ) ? 11 : ( ( kind == 3 ) ? 15 : 10 ) ) ) ) {
                    return fail( "however rooted: tree " + kind + "/" + seed + " has an answer" );
                }
                if ( kind == 2 ) {
                    // the precondition: the answer is INSIDE the branch of one of the twins, so its twin fits alike
                    final ClockRoot.Result b = search( rootedHowever( kind, seed ) );
                    if ( ( b._node.getNumberOfExternalNodes() != 5 ) || !( b._distance > ( 0.05 * b._node.getDistanceToParent() ) )
                            || !( b._distance < ( 0.95 * b._node.getDistanceToParent() ) )
                            || !b._node.getAllExternalDescendants().get( 0 ).getName().startsWith( "a" ) ) {
                        return fail( "however rooted: tree 2/" + seed + ": the answer is inside the branch of the twin named first: "
                                + b._node.getNumberOfExternalNodes() + " tips, " + b._distance + " of " + b._node.getDistanceToParent() );
                    }
                }
                if ( kind == 3 ) {
                    final ClockRoot.Result b = search( rootedHowever( kind, seed ) );
                    if ( ( b._node.getNumberOfExternalNodes() != 5 ) || ( b._distance != b._node.getDistanceToParent() ) ) {
                        return fail( "however rooted: tree 3/" + seed + ": the answer is the middle node, the end of a clade's branch" );
                    }
                }
                final int count = preorder( rootedHowever( kind, seed ) ).size();
                for( int ni = 1; ni < count; ++ni ) {
                    final Phylogeny t = rootedHowever( kind, seed );
                    final PhylogenyNode n = preorder( t ).get( ni );
                    reRoot( t, n, n.getDistanceToParent() * 0.37 );
                    final java.util.Map<String, Double> here = place( t );
                    if ( ( here == null ) || !here.keySet().equals( first.keySet() ) ) {
                        return fail( "however rooted: tree " + kind + "/" + seed + ", rooted above node " + ni + ": no answer" );
                    }
                    for( final String name : first.keySet() ) {
                        if ( !close( here.get( name ), first.get( name ), 1e-9 ) ) {
                            return fail( "however rooted: tree " + kind + "/" + seed + ", rooted above node " + ni + ": another place (" + name
                                    + " at " + here.get( name ) + ", was " + first.get( name ) + ")" );
                        }
                    }
                    ++asked[ kind ];
                }
            }
        }
        return ( ( asked[ 0 ] > 50 ) && ( asked[ 1 ] > 50 ) && ( asked[ 2 ] > 50 ) && ( asked[ 3 ] > 50 ) )
                || fail( "however rooted: asked " + asked[ 0 ] + " " + asked[ 1 ] + " " + asked[ 2 ] + " " + asked[ 3 ] );
    }

    private static String read( final String path ) throws Exception {
        return "file:" + new File( System.getProperty( "user.dir" ), path ).getPath();
    }

    /** A fresh tree: from Nexus text, or from a "file:" path. */
    private static Phylogeny open( final String text ) throws Exception {
        return text.startsWith( "file:" ) ? FigureRenderer.readTrees( new File( text.substring( 5 ) ) )[ 0 ] : parse( text );
    }

    private static String side( final PhylogenyNode n ) {
        final List<String> l = new ArrayList<String>();
        for( final PhylogenyNode t : n.getAllExternalDescendants() ) {
            l.add( t.getName() );
        }
        Collections.sort( l );
        return l.size() + ":" + l.get( 0 ) + ".." + l.get( l.size() - 1 );
    }

    /** What Archaeopteryx.js (54f2396, {@code forester.bestClockRoot}) answers on the same files: the tips under the
     *  node, the distance, the line there and the line at the root the file has. */
    private static boolean jointNumbers() throws Exception {
        final Object[][] theirs = {
                { "forester/test_data/clock/swH1-HA1.nexus", 50, "31:A/swine/Illinois/A01047924/2011|1A.3.2..A/swine/South_Dakota/A02156993/2018|1A.2-3-like",
                        0.1393060882952405, 0.004385374562908497, 0.6066238778484525, 0.011206206687071701, 0.00434714238019987,
                        0.5915897595418261, 0.011723045560203892 },
                { "forester/demo/root-to-tip.xml", 16, "4:Q-1..Q-4", 0.0030662952947550586, 0.003957490535423234, 0.9758563578145704,
                        0.000012624312601701502, 0.003938612645794958, 0.9752480070787302, 0.000012827225291589615 },
                { "forester/demo/best-clock-root.xml", 16, "4:Q-1..Q-4", 0.0030662952947523004, 0.003957490535427294, 0.9758563578163885,
                        0.000012624312600753259, -0.0017777777777776694, 0.060064334273775985, 0.0016113411111111232 } };
        for( final Object[] j : theirs ) {
            final Phylogeny t = open( read( (String) j[ 0 ] ) );
            final ClockRoot.Result b = search( t );
            if ( !b.ok() || b._already_best || ( b._tips != (Integer) j[ 1 ] ) || !side( b._node ).equals( j[ 2 ] ) ) {
                return fail( j[ 0 ] + ": the branch, against Archaeopteryx.js: " + ( b.ok() ? side( b._node ) : b._reason.toString() ) );
            }
            final double[] ours = { b._distance, b._line._rate, b._line._r2, b._line._rss, b._current._rate, b._current._r2, b._current._rss };
            for( int i = 0; i < ours.length; ++i ) {
                final double want = (Double) j[ 3 + i ];
                if ( !close( ours[ i ], want, 1e-9 * Math.abs( want ) ) ) {
                    return fail( j[ 0 ] + ": number " + i + " against Archaeopteryx.js: " + ours[ i ] + ", theirs " + want );
                }
            }
        }
        // the demo's twin: refused, by both
        final ClockRoot.Result none = search( open( read( "forester/demo/best-clock-root-none.xml" ) ) );
        if ( none.ok() || ( none._reason != ClockRoot.Reason.RATE ) || !close( none._current._rate, -0.004458870472682613, 1e-12 ) ) {
            return fail( "best-clock-root-none.xml: refused, nothing rises: " + none._reason );
        }
        return true;
    }

    private static boolean provenance() {
        final String with = TreePanelUtil.rootingProvenanceSentence( TreePanelUtil.clockRootingMethod( 0.0105, Double.valueOf( 0.63 ) ), "flu", 5 );
        if ( !with.equals( "Used the best clock root method (least squares of root-to-tip divergence against tip dates; rate 0.0105, R2 0.63) "
                + "to root tree named \"flu\" with 5 tips." ) ) {
            return fail( "the provenance sentence: " + with );
        }
        if ( !TreePanelUtil.clockRootingMethod( 0.00001234, null )
                .equals( "best clock root method (least squares of root-to-tip divergence against tip dates; rate 1.23e-5)" ) ) {
            return fail( "the method without an R2: " + TreePanelUtil.clockRootingMethod( 0.00001234, null ) );
        }
        return true;
    }

    // ---- Tools > Best Clock Root -----------------------------------------------------------------------------------

    private static MainFrame window( final Phylogeny... trees ) throws Exception {
        final MainFrame[] mf = new MainFrame[ 1 ];
        SwingUtilities.invokeAndWait( () -> mf[ 0 ] = MainFrameApplication.createInstance( trees, new Configuration(), "clock root" ) );
        return mf[ 0 ];
    }

    private static boolean menu() throws Exception {
        final Phylogeny planted = parse( PLANTED );
        planted.setName( "planted" );
        planted.setDescription( "As opened." );
        final MainFrame mf = window( planted );
        final boolean[] ok = { true };
        SwingUtilities.invokeAndWait( () -> {
            try {
                final TreePanel tp = mf.getMainPanel().getCurrentTreePanel();
                final List<String> said = new ArrayList<String>();
                final List<String> asked = new ArrayList<String>();
                final boolean[] answer = { false };
                tp.setRerootDialogsForTest( said::add, w -> {
                    asked.add( w );
                    return answer[ 0 ];
                } );
                // a MAD value left by an earlier MAD-Root: stale once the root moves
                tp.getPhylogeny().getNode( "B" ).getBranchData().addConfidence( new org.forester.phylogeny.data.Confidence( 0.1,
                        org.forester.phylogeny.PhylogenyMethods.MAD_CONFIDENCE_TYPE ) );
                final String before = tp.getPhylogeny().toNewHampshire();
                if ( !mf._best_clock_root_item.isEnabled() || !mf._best_clock_root_item.getText().equals( "Best Clock Root" )
                        || !mf._best_clock_root_item.getToolTipText().startsWith( "Put the root where the clock plot's line fits best" )
                        || ( tp.bestClockRootRefusal() != null ) ) {
                    ok[ 0 ] = fail( "a tree with a root-to-tip clock plot is offered Best Clock Root: " + mf._best_clock_root_item.getToolTipText() );
                }
                final java.awt.Component[] tools = mf._tools_menu.getMenuComponents();
                if ( ( tools[ 0 ] != mf._mad_root_item ) || ( tools[ 1 ] != mf._midpoint_root_item ) || ( tools[ 2 ] != mf._best_clock_root_item ) ) {
                    ok[ 0 ] = fail( "Tools lists MAD-Root, Midpoint-Root, Best Clock Root" );
                }
                // X and Y carry names: the move changes a named clade, so the warning comes first -- declined, nothing happens
                mf._best_clock_root_item.doClick();
                if ( ( asked.size() != 1 ) || !said.isEmpty() || tp.canUndo() || !before.equals( tp.getPhylogeny().toNewHampshire() )
                        || !tp.getPhylogeny().getNode( "B" ).getBranchData().isHasConfidences() ) {
                    ok[ 0 ] = fail( "the node-data warning, declined, changes nothing: asked " + asked + ", said " + said );
                }
                answer[ 0 ] = true;
                mf._best_clock_root_item.doClick();
                final ClockPlot.Data d = tp.clockPlotData();
                if ( ( asked.size() != 2 ) || !tp.canUndo() || ( d == null ) || ( d._fit == null ) || !close( d._fit._rate, 0.01, 1e-9 )
                        || !close( d._fit._r2, 1, 1e-9 ) || !tp.isEdited() ) {
                    ok[ 0 ] = fail( "Best Clock Root moves the root to the planted place: the plot's rate "
                            + ( ( ( d == null ) || ( d._fit == null ) ) ? "none" : String.valueOf( d._fit._rate ) ) );
                }
                final PhylogenyNode root = tp.getPhylogeny().getRoot();
                final PhylogenyNode y = tp.getPhylogeny().getNode( "Y" );
                if ( ( root.getNumberOfDescendants() != 2 ) || ( y.getParent() != root ) || !close( y.getDistanceToParent(), 0.010, 1e-9 )
                        || !close( root.getChildNode( 0 ).getDistanceToParent() + root.getChildNode( 1 ).getDistanceToParent(), 0.015, 1e-9 )
                        || ( tp.getPhylogeny().getNumberOfExternalNodes() != 4 ) ) {
                    ok[ 0 ] = fail( "the root is on the branch above Y, 0.010 from Y, the branch's length kept" );
                }
                // the depth everything aligned stands on is the new root's: D, 0.010 + 0.03 away (it was 0.048)
                if ( !close( tp.maxDistanceToRootForTest(), 0.040, 1e-9 ) ) {
                    ok[ 0 ] = fail( "the tree's depth follows the root: " + tp.maxDistanceToRootForTest() );
                }
                if ( tp.getPhylogeny().getNode( "B" ).getBranchData().isHasConfidences() ) {
                    ok[ 0 ] = fail( "a MAD value does not outlive the root it was computed for" );
                }
                if ( !( "As opened. Used the best clock root method (least squares of root-to-tip divergence against tip dates; rate 0.01, R2 1) "
                        + "to root tree named \"planted\" with 4 tips." ).equals( tp.getPhylogeny().getDescription() ) ) {
                    ok[ 0 ] = fail( "the provenance is appended: " + tp.getPhylogeny().getDescription() );
                }
                // asked again: already there, nothing moves, no new undo step
                final String moved = tp.getPhylogeny().toNewHampshire();
                mf._best_clock_root_item.doClick();
                if ( !said.equals( List.of( ClockRoot.ALREADY_BEST ) ) || ( asked.size() != 2 ) || !moved.equals( tp.getPhylogeny().toNewHampshire() )
                        || !tp.getPhylogeny().getDescription().endsWith( "with 4 tips." )
                        || ( tp.getPhylogeny().getDescription().indexOf( "Used the" ) != tp.getPhylogeny().getDescription().lastIndexOf( "Used the" ) ) ) {
                    ok[ 0 ] = fail( "asked again, it is already the best root: " + said );
                }
                // one Undo takes it all back
                mf.undo();
                final TreePanel back = mf.getMainPanel().getCurrentTreePanel();
                if ( !before.equals( back.getPhylogeny().toNewHampshire() ) || !"As opened.".equals( back.getPhylogeny().getDescription() )
                        || back.canUndo() || !back.getPhylogeny().getNode( "B" ).getBranchData().isHasConfidences() ) {
                    ok[ 0 ] = fail( "one Undo gives the root and the description back" );
                }
                // X collapsed (B, C and D hidden): the new root is INSIDE it, so X is opened -- left collapsed it would
                // now hide A and B, and show C and D
                back.setRerootDialogsForTest( said::add, w -> true );
                back.collapse( back.getPhylogeny().getNode( "X" ) );
                if ( !back.getPhylogeny().getNode( "X" ).isCollapse() || !back.getPhylogeny().getNode( "C" ).isCollapse()
                        || ( back.collapsedTipCountForTest() != 3 ) ) {
                    ok[ 0 ] = fail( "X is collapsed, its tips marked" );
                }
                mf._best_clock_root_item.doClick();
                final ClockPlot.Data folded = back.clockPlotData();
                boolean marks = false;
                for( final PhylogenyNode n : preorder( back.getPhylogeny() ) ) {
                    marks |= n.isCollapse();
                }
                if ( ( folded == null ) || !close( folded._fit._rate, 0.01, 1e-9 ) || marks || ( back.collapsedTipCountForTest() != 0 )
                        || ( PropertyColorScheme.visibleExternalNodes( back.getPhylogeny() ).size() != 4 ) ) {
                    ok[ 0 ] = fail( "a collapsed clade the new root lies in is opened, and nothing stays marked" );
                }
                mf.undo();
                mf.undo();
                // a subtree view is never re-rooted
                back.setRerootDialogsForTest( said::add, w -> true );
                back.subTree( back.getPhylogeny().getNode( "X" ) );
                final String view = back.getPhylogeny().toNewHampshire();
                back.bestClockRoot();
                if ( !back.isCurrentTreeIsSubtree() || !view.equals( back.getPhylogeny().toNewHampshire() ) || back.canUndo() ) {
                    ok[ 0 ] = fail( "a subtree view is not re-rooted" );
                }
            }
            catch ( final Exception e ) {
                e.printStackTrace();
                ok[ 0 ] = false;
            }
            finally {
                mf.dispose();
            }
        } );
        return ok[ 0 ];
    }

    private static boolean answersThatMoveNothing() throws Exception {
        final Object[][] cases = { { NO_RISE, ClockRoot.Reason.RATE._note },
                { FIVE.replace( "B[&num_date=2001]:0.03", "B[&num_date=2001]:-0.03" ), ClockRoot.Reason.NEGATIVE._note },
                { STEM, ClockRoot.Reason.STEM._note }, { ALL_ZERO, ClockRoot.Reason.LENGTHS._note } };
        for( final Object[] c : cases ) {
            final MainFrame mf = window( parse( (String) c[ 0 ] ) );
            final boolean[] ok = { true };
            SwingUtilities.invokeAndWait( () -> {
                try {
                    final TreePanel tp = mf.getMainPanel().getCurrentTreePanel();
                    final List<String> said = new ArrayList<String>();
                    tp.setRerootDialogsForTest( said::add, w -> true );
                    final String before = tp.getPhylogeny().toNewHampshire();
                    final String description = tp.getPhylogeny().getDescription();
                    if ( !mf._best_clock_root_item.isEnabled() ) {
                        ok[ 0 ] = fail( "a tree with a root-to-tip clock plot is offered the search: " + mf._best_clock_root_item.getToolTipText() );
                    }
                    mf._best_clock_root_item.doClick();
                    if ( !said.equals( List.of( c[ 1 ] ) ) || tp.canUndo() || !before.equals( tp.getPhylogeny().toNewHampshire() )
                            || !java.util.Objects.equals( description, tp.getPhylogeny().getDescription() ) || tp.isEdited() ) {
                        ok[ 0 ] = fail( "says \"" + c[ 1 ] + "\" and changes nothing: " + said );
                    }
                }
                catch ( final Exception e ) {
                    e.printStackTrace();
                    ok[ 0 ] = false;
                }
                finally {
                    mf.dispose();
                }
            } );
            if ( !ok[ 0 ] ) {
                return false;
            }
        }
        return true;
    }

    private static boolean greyed() throws Exception {
        final Phylogeny plain = parse( dated( "((A:1,B:2):1,(C:1,D:3):2);" ) );
        final Phylogeny time = parse( "#NEXUS\nBegin trees;\ntree T = [&R] ((A[&height=0]:2,B[&height=1]:1)"
                + "[&height=2]:1,C[&height=0]:3)[&height=3];\nEnd;\n" );
        final Phylogeny clock = parse( FIVE );
        final Phylogeny gap = parse( FIVE.replace( "E[&num_date=2004]", "E" ) );
        final MainFrame mf = window( clock, plain, time, gap );
        final boolean[] ok = { true };
        SwingUtilities.invokeAndWait( () -> {
            try {
                // the LAST tab is selected on open: one tip undated, so no clock plot -- until an edit dates it, and the
                // entry follows the edit at once
                TreePanel tp = mf.getMainPanel().getCurrentTreePanel();
                if ( ( tp.getPhylogeny() != gap ) || mf._best_clock_root_item.isEnabled() ) {
                    ok[ 0 ] = fail( "a tree with an undated tip is not offered the search" );
                }
                tp.getPhylogeny().getNode( "E" ).getNodeData()
                        .setDate( new org.forester.phylogeny.data.Date( "", new java.math.BigDecimal( "2004" ), null, null, "year" ) );
                tp.setEdited( true );
                if ( !mf._best_clock_root_item.isEnabled() || !mf._best_clock_root_item.getToolTipText().startsWith( "Put the root" ) ) {
                    ok[ 0 ] = fail( "the edit that dates the last tip brings the entry back at once: " + mf._best_clock_root_item.getToolTipText() );
                }
                // the time tree: not re-rootable at all
                mf.getMainPanel().getTabbedPane().setSelectedIndex( 2 );
                tp = mf.getMainPanel().getCurrentTreePanel();
                if ( ( tp.getPhylogeny() != time ) || mf._best_clock_root_item.isEnabled()
                        || !Rerooting.TIME_TREE.equals( mf._best_clock_root_item.getToolTipText() ) ) {
                    ok[ 0 ] = fail( "a time tree greys Best Clock Root out as it does every re-rooting: " + mf._best_clock_root_item.getToolTipText() );
                }
                // a tree with no dates: MAD and midpoint are offered, the clock root is not, with its own reason
                mf.getMainPanel().getTabbedPane().setSelectedIndex( 1 );
                tp = mf.getMainPanel().getCurrentTreePanel();
                if ( ( tp.getPhylogeny() != plain ) || !mf._mad_root_item.isEnabled() || mf._best_clock_root_item.isEnabled()
                        || !ClockRoot.Reason.KIND._note.equals( mf._best_clock_root_item.getToolTipText() ) ) {
                    ok[ 0 ] = fail( "a tree without dates greys Best Clock Root out, with the reason: " + mf._best_clock_root_item.getToolTipText() );
                }
                final List<String> said = new ArrayList<String>();
                tp.setRerootDialogsForTest( said::add, w -> true );
                final String before = tp.getPhylogeny().toNewHampshire();
                tp.bestClockRoot(); // reached another way
                if ( !said.equals( List.of( ClockRoot.Reason.KIND._note ) ) || tp.canUndo() || !before.equals( tp.getPhylogeny().toNewHampshire() ) ) {
                    ok[ 0 ] = fail( "reached another way, it says why and changes nothing: " + said );
                }
                // and the tree with dated tips has it back, with its own tooltip
                mf.getMainPanel().getTabbedPane().setSelectedIndex( 0 );
                tp = mf.getMainPanel().getCurrentTreePanel();
                if ( ( tp.getPhylogeny() != clock ) || !mf._best_clock_root_item.isEnabled()
                        || !mf._best_clock_root_item.getToolTipText().startsWith( "Put the root" ) ) {
                    ok[ 0 ] = fail( "the entry follows the tab: " + mf._best_clock_root_item.getToolTipText() );
                }
            }
            catch ( final Exception e ) {
                e.printStackTrace();
                ok[ 0 ] = false;
            }
            finally {
                mf.dispose();
            }
        } );
        return ok[ 0 ];
    }

    private ClockRootTest() {
    }
}
