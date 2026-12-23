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
import java.util.List;

import org.forester.phylogeny.Phylogeny;
import org.forester.phylogeny.PhylogenyNode;
import org.forester.phylogeny.data.PropertiesList;
import org.forester.phylogeny.data.Property;
import org.forester.phylogeny.data.Property.AppliesTo;
import org.forester.phylogeny.iterators.PhylogenyNodeIterator;

/**
 * The events a node states of its branch, as text: what the "Branch Events" display, the hover card and the
 * "Branch Events" search field read. An event is a property with the ref {@link Rerooting#BRANCH_EVENT_REF} that
 * applies to the parent branch and has a value that is not empty once trimmed -- the three conditions of the
 * re-rooting refusal ({@link Rerooting#hasBranchEvents}); its text is the value, trimmed. Pure: no window needed.
 * Joint with Archaeopteryx.js in what a branch shows: its first {@link #SHOWN_ON_BRANCH} events, then how many
 * more ("S:D614G, S:N501Y, nuc:A123G, +5 more"); the hover card lists the first {@link #SHOWN_ON_HOVER}.
 */
final class BranchEventText {

    static final int SHOWN_ON_BRANCH = 3;
    static final int SHOWN_ON_HOVER  = 10;

    private BranchEventText() {
    }

    /** The node's events in the order its file states them; empty (never null) when it states none. */
    static List<String> eventsOf( final PhylogenyNode node ) {
        final PropertiesList properties = ( node == null ) ? null : node.getNodeData().getProperties();
        if ( properties == null ) {
            return Collections.emptyList();
        }
        List<String> events = null;
        for( final Property p : properties.getProperties() ) {
            if ( ( p != null ) && Rerooting.BRANCH_EVENT_REF.equals( p.getRef() ) && ( p.getAppliesTo() == AppliesTo.PARENT_BRANCH )
                    && ( p.getValue() != null ) ) {
                final String value = p.getValue().trim();
                if ( !value.isEmpty() ) {
                    if ( events == null ) {
                        events = new ArrayList<>();
                    }
                    events.add( value );
                }
            }
        }
        return ( events == null ) ? Collections.<String> emptyList() : events;
    }

    /** What a branch shows for these events: the first {@code shown}, comma-separated, then ", +N more". */
    static String label( final List<String> events, final int shown ) {
        if ( ( events == null ) || events.isEmpty() ) {
            return "";
        }
        final StringBuilder sb = new StringBuilder();
        final int n = Math.min( shown, events.size() );
        for( int i = 0; i < n; ++i ) {
            sb.append( i > 0 ? ", " : "" ).append( events.get( i ) );
        }
        if ( events.size() > n ) {
            sb.append( ", +" ).append( events.size() - n ).append( " more" );
        }
        return sb.toString();
    }

    /** What the branch above {@code node} shows; "" when it states no event. */
    static String onBranch( final PhylogenyNode node ) {
        return label( eventsOf( node ), SHOWN_ON_BRANCH );
    }

    /** The nodes of {@code phy} that state an event, in preorder; empty when none does. */
    static List<PhylogenyNode> nodesWithEvents( final Phylogeny phy ) {
        final List<PhylogenyNode> nodes = new ArrayList<>();
        if ( ( phy != null ) && !phy.isEmpty() ) {
            for( final PhylogenyNodeIterator it = phy.iteratorPreorder(); it.hasNext(); ) {
                final PhylogenyNode n = it.next();
                if ( !eventsOf( n ).isEmpty() ) {
                    nodes.add( n );
                }
            }
        }
        return nodes;
    }
}
