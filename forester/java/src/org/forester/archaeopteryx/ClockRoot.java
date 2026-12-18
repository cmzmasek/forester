// Archaeopteryx: the best clock root.
//
// This library is free software; you can redistribute it and/or
// modify it under the terms of the GNU Lesser General Public
// License as published by the Free Software Foundation; either
// version 2.1 of the License, or (at your option) any later version.

package org.forester.archaeopteryx;

import java.util.ArrayList;
import java.util.IdentityHashMap;
import java.util.List;
import java.util.Map;

import org.forester.phylogeny.Phylogeny;
import org.forester.phylogeny.PhylogenyNode;
import org.forester.phylogeny.data.PhylogenyDataUtil;
import org.forester.phylogeny.iterators.PhylogenyNodeIterator;

/**
 * The best clock root: where to put the root so that the clock plot's own line fits best (Christian, 2026-12-17; a
 * JOINT rule with Archaeopteryx.js, ported from its {@code forester.bestClockRoot} -- change it in both programs or in
 * neither).
 * <p>
 * The criterion is the least residual sum of squares of the SAME ordinary least squares the clock plot draws (a tip's
 * date against its divergence from the root, tips only). Only a root that makes the rate POSITIVE counts.
 * <p>
 * THE RULE EXACTLY: each branch's answer is the point on it where the sum of squares is least, on the closed
 * [0, length], and the branch counts only if the line RISES at that point. It is NOT "the lowest sum of squares among
 * all rising points": the sum of squares alone is smallest where every tip is the same distance from the root, where
 * the rate is zero and there is no clock at all; a branch whose best point is that flat one is passed over whole. A
 * consequence: the root this returns can have a LARGER sum of squares than the root the tree has, which is why the
 * present root is measured too and wins any tie ({@link Result#_already_best}).
 * <p>
 * THE GEOMETRY: with the root at distance s from a branch's lower end, every tip below moves away by s and every other
 * tip comes closer by s, so the sum of squares is a quadratic in s and the rate is linear in s. Every branch is scored
 * in constant time from sums gathered in two walks of the tree (down, then up): the search is O(n). The quadratic's
 * leading coefficient is zero where the below/above split is a straight line in date (two sampling dates with one
 * clade each): every position then scores alike, and the branch takes the middle of its positive-rate part.
 * <p>
 * Ties (within {@link #TIE} x the spread of the divergences at the present root) go to the side the branch cuts off
 * with the fewest tips, then its first and last tip name, then the distance -- never the order the nodes come in,
 * which follows the rooting the tree has now. The two branches either side of a two-child root are ONE branch.
 * <p>
 * Only a tree with the root-to-tip clock plot ({@link ClockPlot.Kind#ROOT_TO_TIP}) is searched: a tree whose ancestors
 * are dated states its own root. Pure: reads the tree, changes nothing.
 */
final class ClockRoot {

    /** A tie between two places, relative to the spread of the divergences. */
    static final double TIE = 1e-9;

    /** Why there is no best root. */
    enum Reason {
        /** The tree has no root-to-tip clock plot. */
        KIND( "This tree has no root-to-tip clock plot to fit." ),
        /** A negative branch length: the root would not be where the drawing puts it. */
        NEGATIVE( "This tree has negative branch lengths, so a root placed by the clock would not be where the drawing puts it." ),
        /** No branch with a length. */
        LENGTHS( "This tree has no branch with a length to put a root on." ),
        /** A single branch above the first split. */
        /** (Archaeopteryx.js adds "Re-root it by hand first."; here a hand re-root of such a tree leaves the old root
         *  behind as a leaf, so the advice is left out.) */
        STEM( "This tree has a single branch above its first split, which re-rooting cannot keep." ),
        /** Wherever the line fits best, it does not rise. */
        RATE( "Wherever the line fits this tree best, the divergence does not grow with time, so there is no clock root to move to." );

        /** What the user is told (the wording of Archaeopteryx.js). */
        final String _note;

        Reason( final String note ) {
            _note = note;
        }
    }

    /** What the user is told where the root is there already (the wording of Archaeopteryx.js). */
    static final String ALREADY_BEST = "This is already the best root for the clock plot's line.";

    /** A line: its rate, R-squared (null where the divergences do not vary) and residual sum of squares. */
    static final class Line {

        final double _rate;
        final Double _r2;
        final double _rss;

        Line( final double rate, final Double r2, final double rss ) {
            _rate = rate;
            _r2 = r2;
            _rss = rss;
        }
    }

    /** The answer of {@link #search}. */
    static final class Result {

        /** Null where a best root was found. */
        final Reason        _reason;
        /** Re-root on the branch above this node ... */
        final PhylogenyNode _node;
        /** ... with the root this far from the node, which is what {@code Phylogeny.reRoot(node, distance)} takes. */
        final double        _distance;
        /** The line there. */
        final Line          _line;
        /** The line at the root the tree has; null where the tree was not measured. */
        final Line          _current;
        /** Whether the present root is that place already. */
        final boolean       _already_best;
        /** How many tips the line is over. */
        final int           _tips;

        Result( final Reason reason, final PhylogenyNode node, final double distance, final Line line, final Line current,
                final boolean already_best, final int tips ) {
            _reason = reason;
            _node = node;
            _distance = distance;
            _line = line;
            _current = current;
            _already_best = already_best;
            _tips = tips;
        }

        boolean ok() {
            return _reason == null;
        }
    }

    private ClockRoot() {
    }

    private static Result no( final Reason reason, final Line current, final int tips ) {
        return new Result( reason, null, Double.NaN, null, current, false, tips );
    }

    /** One place a root could go. */
    private static final class Candidate {

        int    _node;
        double _distance;
        double _rss;
        double _rate;
        Double _r2;
        int    _side;
        String _lo;
        String _hi;

        /** The canonical order among tied places. */
        boolean before( final Candidate o ) {
            if ( _side != o._side ) {
                return _side < o._side;
            }
            if ( !_lo.equals( o._lo ) ) {
                return _lo.compareTo( o._lo ) < 0;
            }
            if ( !_hi.equals( o._hi ) ) {
                return _hi.compareTo( o._hi ) < 0;
            }
            return _distance < o._distance;
        }
    }

    private static String least( final String a, final String b ) {
        return ( a == null ) ? b : ( ( ( b != null ) && ( b.compareTo( a ) < 0 ) ) ? b : a );
    }

    private static String most( final String a, final String b ) {
        return ( a == null ) ? b : ( ( ( b != null ) && ( b.compareTo( a ) > 0 ) ) ? b : a );
    }

    /**
     * Where the root would make the clock plot's line fit best.
     *
     * @param whole the WHOLE tree a tab holds
     * @param time the lengths it has in time: on screen, or kept
     * @return never null
     */
    static Result search( final Phylogeny whole, final BranchLengthLayout.TimeLengths time ) {
        if ( ( whole == null ) || whole.isEmpty() || ( ClockPlot.kind( whole, time ) != ClockPlot.Kind.ROOT_TO_TIP ) ) {
            return no( Reason.KIND, null, 0 );
        }
        final ClockPlot.Data data = ClockPlot.data( whole, time, whole );
        if ( ( data == null ) || ( data._fit == null ) ) {
            return no( Reason.KIND, null, 0 );
        }
        final PhylogenyNode top = whole.getRoot();
        // A tree whose root is a stem of single children is refused: nothing hangs off the far side, and re-rooting
        // one leaves the old root behind as a childless node.
        if ( top.getNumberOfDescendants() == 1 ) {
            return no( Reason.STEM, null, 0 );
        }
        // ---- the tree as nodes and parents, in one walk (preorder) ----
        final List<PhylogenyNode> nodes = new ArrayList<PhylogenyNode>();
        final Map<PhylogenyNode, Integer> index_of = new IdentityHashMap<PhylogenyNode, Integer>();
        for( final PhylogenyNodeIterator it = whole.iteratorPreorder(); it.hasNext(); ) {
            final PhylogenyNode n = it.next();
            index_of.put( n, Integer.valueOf( nodes.size() ) );
            nodes.add( n );
        }
        final int count = nodes.size();
        final double[] length = new double[ count ];
        final int[] parent = new int[ count ];
        parent[ 0 ] = -1;
        for( int i = 1; i < count; ++i ) {
            final PhylogenyNode n = nodes.get( i );
            final double l = n.getDistanceToParent();
            length[ i ] = ( ( l != PhylogenyDataUtil.BRANCH_LENGTH_DEFAULT ) && Double.isFinite( l ) ) ? l : 0;
            parent[ i ] = index_of.get( n.getParent() ).intValue();
            // A negative length would put the root outside its own branch: the SEARCH is refused, the tree and its
            // plot stay as they are.
            if ( length[ i ] < 0 ) {
                return no( Reason.NEGATIVE, null, 0 );
            }
        }
        // the tips' dates, centred: dates near 2020 against divergences near 0.01 lose digits in raw sums
        final double sign = data._forward ? 1 : -1; // x = sign x date, so the slope IS the rate
        final double[] x = new double[ count ];
        final boolean[] dated = new boolean[ count ];
        double sum_x = 0;
        int tips = 0;
        for( final ClockPlot.Point p : data._points ) {
            if ( p._tip ) {
                final int i = index_of.get( p._node ).intValue();
                x[ i ] = sign * p._date;
                dated[ i ] = true;
                sum_x += x[ i ];
                ++tips;
            }
        }
        if ( tips < ClockPlot.MIN_TIPS ) {
            return no( Reason.KIND, null, tips );
        }
        final double mean_x = sum_x / tips;
        double sxx = 0;
        for( int i = 0; i < count; ++i ) {
            if ( dated[ i ] ) {
                x[ i ] -= mean_x;
                sxx += x[ i ] * x[ i ];
            }
        }
        if ( !( sxx > 0 ) ) {
            return no( Reason.KIND, null, tips ); // every tip on one date
        }
        // ---- down: over the tips BELOW each node, measured from it ----
        // n (count), d (sum of distances), dd (sum of squares), x (sum of the centred dates), xd (sum of date x
        // distance), and the first and last tip name, which name the side without naming a node
        final int[] b_n = new int[ count ];
        final double[] b_d = new double[ count ];
        final double[] b_dd = new double[ count ];
        final double[] b_x = new double[ count ];
        final double[] b_xd = new double[ count ];
        final String[] b_lo = new String[ count ];
        final String[] b_hi = new String[ count ];
        for( int i = count - 1; i >= 0; --i ) {
            final PhylogenyNode n = nodes.get( i );
            final int kids = n.getNumberOfDescendants();
            if ( kids == 0 ) {
                b_n[ i ] = 1;
                b_x[ i ] = dated[ i ] ? x[ i ] : 0;
                b_lo[ i ] = b_hi[ i ] = ( n.getName() == null ) ? "" : n.getName();
                continue;
            }
            // the children in their order, as Archaeopteryx.js adds them
            for( int k = 0; k < kids; ++k ) {
                final int c = index_of.get( n.getChildNode( k ) ).intValue();
                final double l = length[ c ];
                // every tip under this child is l further from here
                b_n[ i ] += b_n[ c ];
                b_d[ i ] += b_d[ c ] + ( b_n[ c ] * l );
                b_dd[ i ] += b_dd[ c ] + ( 2 * l * b_d[ c ] ) + ( b_n[ c ] * l * l );
                b_x[ i ] += b_x[ c ];
                b_xd[ i ] += b_xd[ c ] + ( l * b_x[ c ] );
                b_lo[ i ] = least( b_lo[ i ], b_lo[ c ] );
                b_hi[ i ] = most( b_hi[ i ], b_hi[ c ] );
            }
        }
        final int all_n = b_n[ 0 ];
        final double all_x = b_x[ 0 ];
        // ---- up: the same sums over EVERY tip, measured from each node, and the first and last name above it ----
        final double[] t_d = new double[ count ];
        final double[] t_dd = new double[ count ];
        final double[] t_xd = new double[ count ];
        final String[] a_lo = new String[ count ];
        final String[] a_hi = new String[ count ];
        t_d[ 0 ] = b_d[ 0 ];
        t_dd[ 0 ] = b_dd[ 0 ];
        t_xd[ 0 ] = b_xd[ 0 ];
        for( int i = 0; i < count; ++i ) {
            final PhylogenyNode n = nodes.get( i );
            final int kids = n.getNumberOfDescendants();
            if ( kids == 0 ) {
                continue;
            }
            final int[] kid = new int[ kids ];
            for( int k = 0; k < kids; ++k ) {
                kid[ k ] = index_of.get( n.getChildNode( k ) ).intValue();
            }
            // the names on each child's far side: everything above n, and every sibling's subtree
            final String[] pre_lo = new String[ kids ], pre_hi = new String[ kids ], suf_lo = new String[ kids ], suf_hi = new String[ kids ];
            String lo = a_lo[ i ], hi = a_hi[ i ];
            for( int k = 0; k < kids; ++k ) {
                pre_lo[ k ] = lo;
                pre_hi[ k ] = hi;
                lo = least( lo, b_lo[ kid[ k ] ] );
                hi = most( hi, b_hi[ kid[ k ] ] );
            }
            lo = null;
            hi = null;
            for( int k = kids - 1; k >= 0; --k ) {
                suf_lo[ k ] = lo;
                suf_hi[ k ] = hi;
                lo = least( lo, b_lo[ kid[ k ] ] );
                hi = most( hi, b_hi[ kid[ k ] ] );
            }
            for( int k = 0; k < kids; ++k ) {
                final int c = kid[ k ];
                final double l = length[ c ];
                // from n, the tips below this child are l further away; what is left is everything else, seen from n
                final int out_n = all_n - b_n[ c ];
                final double out_d = t_d[ i ] - ( b_d[ c ] + ( b_n[ c ] * l ) );
                final double out_dd = t_dd[ i ] - ( b_dd[ c ] + ( 2 * l * b_d[ c ] ) + ( b_n[ c ] * l * l ) );
                final double out_xd = t_xd[ i ] - ( b_xd[ c ] + ( l * b_x[ c ] ) );
                final double out_x = all_x - b_x[ c ];
                // and from the child they are l further still
                t_d[ c ] = b_d[ c ] + out_d + ( out_n * l );
                t_dd[ c ] = b_dd[ c ] + out_dd + ( 2 * l * out_d ) + ( out_n * l * l );
                t_xd[ c ] = b_xd[ c ] + out_xd + ( l * out_x );
                a_lo[ c ] = least( pre_lo[ k ], suf_lo[ k ] );
                a_hi[ c ] = most( pre_hi[ k ], suf_hi[ k ] );
            }
        }
        // ---- every branch of the unrooted tree ----
        // A node carries the branch above it, EXCEPT a child of a two-child root: those two branches are one branch
        // of the unrooted tree, scored once, measured from the first child's end.
        final boolean merged = top.getNumberOfDescendants() == 2;
        final int m0 = merged ? index_of.get( top.getChildNode( 0 ) ).intValue() : -1;
        final int m1 = merged ? index_of.get( top.getChildNode( 1 ) ).intValue() : -1;
        final List<Candidate> candidates = new ArrayList<Candidate>();
        boolean any_branch = false;
        for( int i = 1; i <= count; ++i ) {
            final int node;
            final double l;
            if ( i == count ) {
                if ( !merged ) {
                    break;
                }
                node = m0;
                l = length[ m0 ] + length[ m1 ];
            }
            else {
                any_branch |= length[ i ] > 0;
                if ( ( i == m0 ) || ( i == m1 ) ) {
                    continue;
                }
                node = i;
                l = length[ i ];
            }
            final int n_below = b_n[ node ];
            final int n_above = all_n - n_below;
            if ( ( n_below == 0 ) || ( n_above == 0 ) || !( l > 0 ) ) {
                continue;
            }
            // sums over every tip, as seen from this node: d is the distance with the root AT the node (s = 0),
            // sigma is +1 below, -1 above
            final double sum_d = t_d[ node ];
            final double sum_s = n_below - n_above;
            final double sum_ds = ( 2 * b_d[ node ] ) - t_d[ node ];
            // the line, as a function of s:   sxy(s) = a0 + a1 s        syy(s) = b0 + b1 s + b2 s^2
            final double a0 = t_xd[ node ]; // the dates are centred, so no mean term
            final double a1 = ( 2 * b_x[ node ] ) - all_x;
            final double b0 = t_dd[ node ] - ( ( sum_d * sum_d ) / all_n );
            final double b1 = 2 * ( sum_ds - ( ( sum_d * sum_s ) / all_n ) );
            final double b2 = all_n - ( ( sum_s * sum_s ) / all_n );
            // the quadratic in s, after the line is taken out
            final double q = b2 - ( ( a1 * a1 ) / sxx );
            final double p = b1 - ( ( 2 * a0 * a1 ) / sxx );
            final double s;
            if ( q > ( 1e-12 * Math.max( b2, Double.MIN_VALUE ) ) ) {
                s = Math.min( l, Math.max( 0, -p / ( 2 * q ) ) );
            }
            else {
                // flat: every position scores alike, so take the middle of the part where the rate is positive
                double from = 0;
                double to = l;
                if ( a1 > 0 ) {
                    from = Math.max( from, -a0 / a1 );
                }
                else if ( a1 < 0 ) {
                    to = Math.min( to, -a0 / a1 );
                }
                else if ( !( a0 > 0 ) ) {
                    continue; // no rate is positive here
                }
                if ( !( from <= to ) ) {
                    continue;
                }
                s = ( from + to ) / 2;
            }
            final double sxy = a0 + ( a1 * s );
            final double syy = b0 + ( b1 * s ) + ( b2 * s * s );
            if ( !Double.isFinite( s ) || !( ( sxy / sxx ) > 0 ) ) {
                continue; // the closed interval's answer, or nothing
            }
            final boolean small = n_below <= n_above;
            final Candidate c = new Candidate();
            c._node = node;
            c._distance = s;
            c._rss = syy - ( ( sxy * sxy ) / sxx );
            c._rate = sxy / sxx;
            c._r2 = ( syy > 0 ) ? Double.valueOf( ( sxy * sxy ) / ( sxx * syy ) ) : null;
            c._side = Math.min( n_below, n_above );
            final String lo = small ? b_lo[ node ] : a_lo[ node ];
            final String hi = small ? b_hi[ node ] : a_hi[ node ];
            c._lo = ( lo == null ) ? "" : lo;
            c._hi = ( hi == null ) ? "" : hi;
            candidates.add( c );
        }
        // ---- the line at the root the tree has now, from the plain arithmetic ----
        final Map<Long, Double> dist = ClockPlot.rootToTipDistances( whole );
        double sy = 0;
        for( int i = 0; i < count; ++i ) {
            if ( dated[ i ] ) {
                sy += dist.get( nodes.get( i ).getId() ).doubleValue();
            }
        }
        final double my = sy / tips;
        double cur_syy = 0;
        double cur_sxy = 0;
        for( int i = 0; i < count; ++i ) {
            if ( dated[ i ] ) {
                final double dy = dist.get( nodes.get( i ).getId() ).doubleValue() - my;
                cur_syy += dy * dy;
                cur_sxy += x[ i ] * dy;
            }
        }
        // a sum of squares is never negative: the sums cancel to a few 1e-18 below zero on a tree that fits exactly
        final Line current = new Line( cur_sxy / sxx,
                                       ( cur_syy > 0 ) ? Double.valueOf( ( cur_sxy * cur_sxy ) / ( sxx * cur_syy ) ) : null,
                                       Math.max( 0, cur_syy - ( ( cur_sxy * cur_sxy ) / sxx ) ) );
        if ( candidates.isEmpty() ) {
            // two different answers: nothing to place a root ON, and nothing that rises where it fits best
            return no( any_branch ? Reason.RATE : Reason.LENGTHS, current, all_n );
        }
        // The best, in TWO passes: "within a tolerance" is not transitive, so comparing pairs in a loop would let the
        // order of the list -- which follows the rooting the tree has now -- decide. The least sum of squares first,
        // then the ONE canonical key among everything within the tolerance of it.
        final double tie = TIE * Math.max( cur_syy, Double.MIN_VALUE );
        double least = candidates.get( 0 )._rss;
        for( final Candidate c : candidates ) {
            least = Math.min( least, c._rss );
        }
        Candidate best = null;
        for( final Candidate c : candidates ) {
            if ( ( c._rss <= ( least + tie ) ) && ( ( best == null ) || c.before( best ) ) ) {
                best = c;
            }
        }
        final double rss = Math.max( 0, best._rss );
        return new Result( null,
                           nodes.get( best._node ),
                           best._distance,
                           new Line( best._rate, best._r2, rss ),
                           current,
                           ( current._rate > 0 ) && ( current._rss <= ( rss + tie ) ),
                           all_n );
    }
}
