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

import java.util.ArrayList;
import java.util.Collections;
import java.util.IdentityHashMap;
import java.util.List;
import java.util.Map;
import java.util.Set;

import org.forester.phylogeny.Phylogeny;
import org.forester.phylogeny.PhylogenyNode;

/**
 * A tree narrowed to some of its tips, for the picture only ("Show Only Matches"): every node on the way to a kept
 * tip has its list of children narrowed to the ones that lead to one, and the children taken out wait here. So
 * everything that reads the tree -- the layout, the legends, the alignment -- sees the tips shown, and nothing has
 * to be taught. A node left with one child stays, its lengths as they are, so every tip keeps its distance from the
 * root. No parent is changed: a child taken out still names its parent. As Archaeopteryx.js ({@code _tipFilter}).
 * <p>
 * THE RULE FOR ANYTHING NEW: what must see or change the WHOLE tree (a search, a re-rooting, an edit, a tree written
 * to a file, an undo step) asks {@code TreePanel} for it first ({@code readWholeTree}, {@code workOnWholeTree}).
 * <p>
 * {@link #lift()} puts back what was taken out, not the lists as they were: a node whose children changed places,
 * or changed, while it was narrowed (a swap, a re-rooting nobody announced) keeps what it has and gets its hidden
 * children back after them.
 */
final class TipFilter {

    private final Map<PhylogenyNode, List<PhylogenyNode>> _whole = new IdentityHashMap<>();
    private final Map<PhylogenyNode, List<PhylogenyNode>> _kept  = new IdentityHashMap<>();
    private final PhylogenyNode                           _root;
    private final int                                     _shown;
    private final int                                     _total;
    private boolean                                       _narrowed;

    private TipFilter( final PhylogenyNode root, final int shown, final int total ) {
        _root = root;
        _shown = shown;
        _total = total;
    }

    /** The tips shown. */
    int shown() {
        return _shown;
    }

    /** The tips of the tree before it was narrowed. */
    int total() {
        return _total;
    }

    /** The root of the tree narrowed. */
    PhylogenyNode root() {
        return _root;
    }

    /** Whether the lists are narrowed now ({@link #lift()} and {@link #narrowAgain()} switch). */
    boolean isNarrowed() {
        return _narrowed;
    }

    /** The tips of {@code phy}, counted from its root (a subtree view's tips are its own). */
    static int countTips( final Phylogeny phy ) {
        if ( ( phy == null ) || phy.isEmpty() ) {
            return 0;
        }
        int tips = 0;
        final List<PhylogenyNode> stack = new ArrayList<>();
        stack.add( phy.getRoot() );
        while ( !stack.isEmpty() ) {
            final PhylogenyNode n = stack.remove( stack.size() - 1 );
            if ( n.isExternal() ) {
                ++tips;
            }
            else {
                stack.addAll( n.getDescendants() );
            }
        }
        return tips;
    }

    /**
     * Narrows {@code phy} to {@code tips} (by identity) and returns what it took out; null, with the tree untouched,
     * where no tip of the tree is among them or none would be taken out. The caller has the tree's cached counts
     * and node lists worked out again.
     */
    static TipFilter narrow( final Phylogeny phy, final Set<PhylogenyNode> tips ) {
        if ( ( phy == null ) || phy.isEmpty() || ( tips == null ) || tips.isEmpty() ) {
            return null;
        }
        final List<PhylogenyNode> order = new ArrayList<>();
        final List<PhylogenyNode> stack = new ArrayList<>();
        stack.add( phy.getRoot() );
        while ( !stack.isEmpty() ) {
            final PhylogenyNode n = stack.remove( stack.size() - 1 );
            order.add( n );
            if ( !n.isExternal() ) {
                stack.addAll( n.getDescendants() );
            }
        }
        // children before parents: a tip stays where it is asked for, a clade where any of its children stays
        final Set<PhylogenyNode> stays = Collections.newSetFromMap( new IdentityHashMap<PhylogenyNode, Boolean>() );
        final Map<PhylogenyNode, List<PhylogenyNode>> kept = new IdentityHashMap<>();
        int shown = 0;
        int total = 0;
        for ( int i = order.size() - 1; i >= 0; --i ) {
            final PhylogenyNode n = order.get( i );
            if ( n.isExternal() ) {
                ++total;
                if ( tips.contains( n ) ) {
                    ++shown;
                    stays.add( n );
                }
                continue;
            }
            final List<PhylogenyNode> kids = new ArrayList<>();
            for ( final PhylogenyNode c : n.getDescendants() ) {
                if ( stays.contains( c ) ) {
                    kids.add( c );
                }
            }
            if ( !kids.isEmpty() ) {
                stays.add( n );
                if ( kids.size() != n.getNumberOfDescendants() ) {
                    kept.put( n, kids );
                }
            }
        }
        if ( kept.isEmpty() || !stays.contains( phy.getRoot() ) ) {
            return null;
        }
        final TipFilter f = new TipFilter( phy.getRoot(), shown, total );
        for ( final Map.Entry<PhylogenyNode, List<PhylogenyNode>> e : kept.entrySet() ) {
            final PhylogenyNode n = e.getKey();
            f._whole.put( n, new ArrayList<>( n.getDescendants() ) );
            f._kept.put( n, e.getValue() );
            set( n, e.getValue() );
        }
        f._narrowed = true;
        return f;
    }

    private static void set( final PhylogenyNode n, final List<PhylogenyNode> children ) {
        final List<PhylogenyNode> live = n.getDescendants();
        live.clear();
        live.addAll( children );
    }

    private static boolean same( final List<PhylogenyNode> a, final List<PhylogenyNode> b ) {
        if ( a.size() != b.size() ) {
            return false;
        }
        for ( int i = 0; i < a.size(); ++i ) {
            if ( a.get( i ) != b.get( i ) ) {
                return false;
            }
        }
        return true;
    }

    /**
     * Puts every child taken out back under its node. A node that still has the children it was left with gets its
     * list as it was. One whose children changed meanwhile keeps them as they are now, and the ones taken out that
     * still name it as their parent follow them.
     */
    void lift() {
        if ( !_narrowed ) {
            return;
        }
        for ( final Map.Entry<PhylogenyNode, List<PhylogenyNode>> e : _whole.entrySet() ) {
            final PhylogenyNode n = e.getKey();
            final List<PhylogenyNode> kept = _kept.get( n );
            if ( same( n.getDescendants(), kept ) ) {
                // untouched: its children as they were, in their order -- but for one an edit gave to another node
                final List<PhylogenyNode> back = new ArrayList<>();
                for ( final PhylogenyNode c : e.getValue() ) {
                    if ( containsSame( kept, c ) || ( c.getParent() == n ) ) {
                        back.add( c );
                    }
                }
                set( n, back );
                continue;
            }
            final List<PhylogenyNode> now = new ArrayList<>( n.getDescendants() );
            for ( final PhylogenyNode c : e.getValue() ) {
                if ( !containsSame( kept, c ) && !containsSame( now, c ) && ( c.getParent() == n ) ) {
                    now.add( c );
                }
            }
            set( n, now );
        }
        _narrowed = false;
    }

    /**
     * Narrows again exactly as before, after a {@link #lift()} for a READ: only where nothing changed the tree's
     * shape in between.
     */
    void narrowAgain() {
        if ( _narrowed ) {
            return;
        }
        for ( final Map.Entry<PhylogenyNode, List<PhylogenyNode>> e : _kept.entrySet() ) {
            set( e.getKey(), e.getValue() );
        }
        _narrowed = true;
    }

    private static boolean containsSame( final List<PhylogenyNode> nodes, final PhylogenyNode n ) {
        for ( final PhylogenyNode m : nodes ) {
            if ( m == n ) {
                return true;
            }
        }
        return false;
    }

    /** Whether {@code other} shows the same tips of the same tree by the same narrowing. */
    boolean sameAs( final TipFilter other ) {
        if ( ( other == null ) || ( other._root != _root ) || ( other._shown != _shown ) || ( other._total != _total )
                || ( other._kept.size() != _kept.size() ) ) {
            return false;
        }
        for ( final Map.Entry<PhylogenyNode, List<PhylogenyNode>> e : _kept.entrySet() ) {
            final List<PhylogenyNode> o = other._kept.get( e.getKey() );
            if ( ( o == null ) || !same( o, e.getValue() ) ) {
                return false;
            }
        }
        return true;
    }
}
