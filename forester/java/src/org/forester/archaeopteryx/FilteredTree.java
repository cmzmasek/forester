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
import java.util.HashSet;
import java.util.List;
import java.util.Set;

import org.forester.phylogeny.Phylogeny;
import org.forester.phylogeny.PhylogenyMethods;
import org.forester.phylogeny.PhylogenyNode;
import org.forester.util.ForesterUtil;

/**
 * "Tree from Tips Shown": the tips Show Only Matches leaves in the picture, cut out into a tree of their
 * own. The cut is made on a copy of the WHOLE tree, so a clade left with one branch has its lengths summed into the
 * branch above; the tree it is cut from is left as it is. Name and provenance sentence are those of Archaeopteryx.js
 * (forester.filteredTreeName, filteredTreeDescription, searchSpecText).
 */
final class FilteredTree {

    private FilteredTree() {
    }

    /** {@code mammals_12tips} ({@code _1tip}); {@code tree} for a parent without a name. A file suffix is dropped. */
    static String name( final String parent_name, final int count ) {
        final String stripped = MainFrameApplication.stripShortExtension( parent_name );
        return ( ForesterUtil.isEmpty( stripped ) ? "tree" : stripped ) + "_" + count + ( count == 1 ? "tip" : "tips" );
    }

    /** The search panel's word for a mode, without the symbol the selector adds as a hint. */
    static String modeWord( final SearchMode mode ) {
        switch ( mode ) {
            case CONTAINS:
                return "contains";
            case STARTS_WITH:
                return "starts with";
            case ENDS_WITH:
                return "ends with";
            case WHOLE_WORD:
                return "whole word";
            case REGEX:
                return "regex";
            case EQ:
                return "equals";
            case NE:
                return "not equal";
            case LT:
                return "less than";
            case LE:
                return "at most";
            case GT:
                return "greater than";
            case GE:
                return "at least";
            default:
                return "range";
        }
    }

    /**
     * One search box in words: {@code "Asia" in region (contains, case-sensitive)}, a range as {@code "2010" to
     * "2012" in num_date (range)}. Empty for a box that asks nothing. {@code box} is a box as a figure keeps it
     * ({@link ControlPanel#searchStateForFigure}).
     */
    static String searchText( final String box, final boolean case_sensitive, final boolean inverse ) {
        final String[] p = ( box == null ) ? new String[ 0 ] : box.split( "~", -1 );
        if ( p.length != 4 ) {
            return "";
        }
        final String v = ControlPanel.figurePartBack( p[ 2 ] ).trim();
        if ( v.isEmpty() ) {
            return "";
        }
        SearchMode mode;
        try {
            mode = SearchMode.valueOf( p[ 1 ] );
        }
        catch ( final IllegalArgumentException e ) {
            return "";
        }
        String value = "\"" + v + "\"";
        if ( mode == SearchMode.RANGE ) {
            value += " to \"" + ControlPanel.figurePartBack( p[ 3 ] ).trim() + "\"";
        }
        String how = modeWord( mode );
        if ( case_sensitive ) {
            how += ", case-sensitive";
        }
        if ( inverse ) {
            how += ", inverted";
        }
        return value + " in " + ControlPanel.figurePartBack( p[ 0 ] ) + " (" + how + ")";
    }

    /**
     * The provenance sentence: {@code Kept the 12 tips shown by the search for "Asia" in region (contains) in tree
     * named "mammals" with 40 tips.} {@code ask} is what the filter was made of: { box A, box B, combine, match case,
     * inverse } ({@link TreePanel#tipFilterAsk}), or null.
     */
    static String description( final String[] ask, final int count, final String parent_name, final int parent_tips ) {
        final List<String> texts = new ArrayList<>();
        String combine = "independent";
        if ( ( ask != null ) && ( ask.length == 5 ) ) {
            final boolean cs = Boolean.parseBoolean( ask[ 3 ] );
            final boolean inv = Boolean.parseBoolean( ask[ 4 ] );
            for( int i = 0; i < 2; ++i ) {
                final String t = searchText( ask[ i ], cs, inv );
                if ( !t.isEmpty() ) {
                    texts.add( t );
                }
            }
            combine = ask[ 2 ];
        }
        final String search;
        if ( texts.isEmpty() ) {
            search = "a search";
        }
        else if ( texts.size() == 1 ) {
            search = "the search for " + texts.get( 0 );
        }
        else if ( "and".equals( combine ) ) {
            search = "the searches for " + texts.get( 0 ) + " AND " + texts.get( 1 );
        }
        else if ( "or".equals( combine ) ) {
            search = "the searches for " + texts.get( 0 ) + " OR " + texts.get( 1 );
        }
        else {
            search = "the searches for " + texts.get( 0 ) + " and for " + texts.get( 1 );
        }
        return "Kept the " + count + ( count == 1 ? " tip" : " tips" ) + " shown by " + search + " in tree named \""
                + ( ForesterUtil.isEmpty( parent_name ) ? "tree" : parent_name ) + "\" with " + parent_tips
                + ( parent_tips == 1 ? " tip." : " tips." );
    }

    /**
     * A copy of {@code whole} holding only the tips whose ids are in {@code keep} (at least one), pruned as Select
     * Representative Tips prunes: a node left with one child gives way to it, the lengths summed, its branch events
     * handed down; the root keeps the original root's own length. {@code whole} is not changed.
     */
    static Phylogeny cut( final Phylogeny whole, final Set<Long> keep ) {
        final List<PhylogenyNode> tips = whole.getExternalNodes();
        final Phylogeny copy = whole.copy();
        final List<PhylogenyNode> copied = copy.getExternalNodes(); // (a copy keeps the order of the tips)
        final Set<Long> gone = new HashSet<>();
        for( int i = 0; i < tips.size(); ++i ) {
            if ( !keep.contains( tips.get( i ).getId() ) ) {
                gone.add( copied.get( i ).getId() );
            }
        }
        if ( gone.size() == tips.size() ) {
            throw new IllegalArgumentException( "at least one tip must be kept" );
        }
        PhylogenyMethods.deleteExternalNodesNegativeSelection( gone, copy );
        return copy;
    }
}
