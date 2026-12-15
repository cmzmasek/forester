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

import java.io.File;
import java.util.ArrayList;
import java.util.List;
import java.util.Random;

import org.forester.phylogeny.Phylogeny;
import org.forester.phylogeny.PhylogenyNode;
import org.forester.phylogeny.data.PhylogenyDataUtil;
import org.forester.phylogeny.iterators.PhylogenyNodeIterator;

/**
 * {@link TreePanel#treeHeight} is {@link Phylogeny#calculateHeight(boolean) calculateHeight(false)} in one pass, and
 * must give the same number TO THE LAST BIT (the preferred size, the fit and the overview are made from it): compared
 * bit for bit on every tree of every demo file and on random trees whose lengths are positive, zero, negative, NaN,
 * missing, infinite, tiny and huge, with polytomies, single-child nodes and collapsed clades (which do not count).
 * Literal pins: a path whose sum depends on the ORDER it is taken in (tip upward 0.3 + 0.2 + 0.1 = 0.6; root downward
 * 0.6000000000000001), the empty tree, a lone root, and a caterpillar 200,000 deep (no recursion; the old method would
 * take minutes there, so the expected height is the exact count of unit branches).
 */
public final class TreeHeightTest {

    public static void main( final String[] args ) {
        final boolean ok = test();
        System.out.println( "TreeHeight: " + ( ok ? "OK." : "FAILED." ) );
        System.exit( ok ? 0 : 1 );
    }

    public static boolean test() {
        final boolean[] ok = { true };
        demosOk( ok );
        randomOk( ok );
        literalsOk( ok );
        return ok[ 0 ];
    }

    private static void same( final boolean[] ok, final String what, final Phylogeny p ) {
        final double fast = TreePanel.treeHeight( p );
        final double slow = p.calculateHeight( false );
        if ( Double.doubleToRawLongBits( fast ) != Double.doubleToRawLongBits( slow ) ) {
            fail( ok, what + ": " + fast + " but calculateHeight(false) says " + slow );
        }
    }

    /** Every tree of every demo file the viewer reads. */
    private static void demosOk( final boolean[] ok ) {
        final File dir = new File( System.getProperty( "user.dir" ), "forester/demo" );
        final File[] files = dir.listFiles();
        if ( files == null ) {
            fail( ok, "no demo folder at " + dir.getAbsolutePath() );
            return;
        }
        int trees = 0;
        for( final File f : files ) {
            final String n = f.getName();
            if ( !( n.endsWith( ".xml" ) || n.endsWith( ".nwk" ) || n.endsWith( ".nex" ) || n.endsWith( ".tre" )
                    || n.endsWith( ".json" ) ) ) {
                continue;
            }
            try {
                for( final Phylogeny p : FigureRenderer.readTrees( f ) ) {
                    same( ok, n, p );
                    ++trees;
                }
            }
            catch ( final Exception e ) {
                fail( ok, "could not read the demo " + n + ": " + e );
            }
        }
        if ( trees < 80 ) {
            fail( ok, "only " + trees + " demo trees compared (expected the whole folder, 80+)" );
        }
    }

    private static final double[] ODD = { 0.0, -1.0, -0.0, Double.NaN, PhylogenyDataUtil.BRANCH_LENGTH_DEFAULT,
            Double.POSITIVE_INFINITY, 1e-300, 1e300, 0.1, 0.2, 0.3, 1.0 / 3.0 };

    private static double length( final Random r ) {
        final int k = r.nextInt( 10 );
        if ( k == 0 ) {
            return ODD[ r.nextInt( ODD.length ) ];
        }
        // spread over many magnitudes, so the sums round
        return r.nextDouble() * Math.pow( 10, r.nextInt( 9 ) - 4 );
    }

    /** Random shapes: 1-4 children a node (single-child nodes included), some clades collapsed. */
    private static Phylogeny random( final Random r, final int nodes ) {
        final PhylogenyNode root = new PhylogenyNode();
        root.setDistanceToParent( length( r ) );
        final List<PhylogenyNode> open = new ArrayList<>();
        open.add( root );
        int made = 1;
        while ( ( made < nodes ) && !open.isEmpty() ) {
            final PhylogenyNode n = open.remove( r.nextInt( open.size() ) );
            final int kids = 1 + r.nextInt( 4 );
            for( int i = 0; ( i < kids ) && ( made < nodes ); ++i ) {
                final PhylogenyNode c = new PhylogenyNode();
                c.setDistanceToParent( length( r ) );
                n.addAsChild( c );
                open.add( c );
                ++made;
            }
        }
        final Phylogeny p = new Phylogeny();
        p.setRoot( root );
        p.setRooted( true );
        for( final PhylogenyNodeIterator it = p.iteratorPreorder(); it.hasNext(); ) {
            final PhylogenyNode n = it.next();
            if ( !n.isExternal() && ( r.nextInt( 12 ) == 0 ) ) {
                n.setCollapse( true ); // calculateHeight(false) ignores collapsing, and so must this
            }
        }
        return p;
    }

    private static void randomOk( final boolean[] ok ) {
        final Random r = new Random( 20261215L );
        for( int t = 0; t < 400; ++t ) {
            same( ok, "random tree " + t, random( r, 1 + r.nextInt( ( t < 300 ) ? 60 : 3000 ) ) );
        }
    }

    private static void literalsOk( final boolean[] ok ) {
        // the order a path is summed in: tip upward as calculateHeight does, (0.3 + 0.2) + 0.1 = 0.6 exactly;
        // root downward, (0.1 + 0.2) + 0.3 = 0.6000000000000001
        final PhylogenyNode root = new PhylogenyNode();
        root.setDistanceToParent( 0.1 );
        final PhylogenyNode mid = new PhylogenyNode();
        mid.setDistanceToParent( 0.2 );
        final PhylogenyNode tip = new PhylogenyNode();
        tip.setDistanceToParent( 0.3 );
        root.addAsChild( mid );
        mid.addAsChild( tip );
        final Phylogeny path = new Phylogeny();
        path.setRoot( root );
        if ( TreePanel.treeHeight( path ) != 0.6 ) {
            fail( ok, "the path 0.1 / 0.2 / 0.3 must be summed from the tip: 0.6, got " + TreePanel.treeHeight( path ) );
        }
        same( ok, "the path 0.1 / 0.2 / 0.3", path );
        // nothing, and a lone root (its own branch counts; a missing one does not)
        if ( TreePanel.treeHeight( new Phylogeny() ) != 0.0 ) {
            fail( ok, "an empty tree has height 0" );
        }
        if ( TreePanel.treeHeight( null ) != 0.0 ) {
            fail( ok, "no tree has height 0" );
        }
        final PhylogenyNode lone = new PhylogenyNode();
        lone.setDistanceToParent( 2.5 );
        final Phylogeny one = new Phylogeny();
        one.setRoot( lone );
        if ( TreePanel.treeHeight( one ) != 2.5 ) {
            fail( ok, "a lone root with a branch of 2.5 has height 2.5, got " + TreePanel.treeHeight( one ) );
        }
        same( ok, "a lone root", one );
        lone.setDistanceToParent( PhylogenyDataUtil.BRANCH_LENGTH_DEFAULT );
        if ( TreePanel.treeHeight( one ) != 0.0 ) {
            fail( ok, "a lone root without a branch length has height 0" );
        }
        // a caterpillar 200,000 deep, every branch 1 but the root's (none): the height is the count of branches
        final int depth = 200000;
        final PhylogenyNode top = new PhylogenyNode();
        PhylogenyNode spine = top;
        for( int i = 0; i < depth; ++i ) {
            final PhylogenyNode leaf = new PhylogenyNode();
            leaf.setDistanceToParent( 1.0 );
            final PhylogenyNode next = new PhylogenyNode();
            next.setDistanceToParent( 1.0 );
            spine.addAsChild( leaf );
            spine.addAsChild( next );
            spine = next;
        }
        final Phylogeny caterpillar = new Phylogeny();
        caterpillar.setRoot( top );
        try {
            final double h = TreePanel.treeHeight( caterpillar );
            if ( h != depth ) {
                fail( ok, "a caterpillar " + depth + " deep: height " + h );
            }
        }
        catch ( final StackOverflowError e ) {
            fail( ok, "a caterpillar " + depth + " deep overflowed the stack" );
        }
    }

    private static void fail( final boolean[] ok, final String msg ) {
        System.out.println( "  [TreeHeightTest] " + msg );
        ok[ 0 ] = false;
    }

    private TreeHeightTest() {
    }
}
