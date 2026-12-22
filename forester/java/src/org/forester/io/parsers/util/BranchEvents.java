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

package org.forester.io.parsers.util;

import java.util.regex.Pattern;

import org.forester.phylogeny.PhylogenyNode;
import org.forester.phylogeny.data.PropertiesList;
import org.forester.phylogeny.data.Property;
import org.forester.phylogeny.data.Property.AppliesTo;

/**
 * The mutations a file states for a branch, read into one branch event each: a property
 * {@code ref="aptx:branch_event" datatype="xsd:string" applies_to="parent_branch"} on the node below the branch,
 * with no unit. Joint with Archaeopteryx.js (Christian, 2026-12-22), as tree I/O is: a tree read from either
 * format and saved as phyloXML is the same file from both programs.
 * <p>
 * An event says what its file says and no more: Auspice names the gene or "nuc" for every list, so its events
 * carry that prefix ("nuc:A123G", "S:D614G"); a bracket annotation does not say whether "A123G" is a nucleotide
 * or an amino-acid change (TreeTime writes either, by the alignment it was run on), so it is written as it stands.
 */
public final class BranchEvents {

    public static final String   REF               = "aptx:branch_event";
    /** {@code <from><position><to>}, one character each side: "A123G", "Y409-", "*5Q". */
    private static final Pattern BARE              = Pattern.compile( "[A-Za-z*-][0-9]+[A-Za-z*-]" );
    /**
     * A mutation with one prefix or more: "S:D614G", "ORF1ab:nsp3:K5R". A prefix is letters, digits, "_", "." and
     * "-" only, and does not BEGIN with a mutation followed by a joining character (a list such as "S:W34J-N:A1G"
     * is not one mutation with the prefix "W34J-N").
     */
    private static final Pattern PREFIXED          = Pattern
            .compile( "(?:(?![A-Za-z*-][0-9]+[A-Za-z*-][^A-Za-z0-9:])[A-Za-z0-9_.-]+:)+[A-Za-z*-][0-9]+[A-Za-z*-]" );

    private BranchEvents() {
    }

    /** Adds one event to the node's properties, after those it has. */
    public static void add( final PhylogenyNode node, final String value ) {
        PropertiesList pl = node.getNodeData().getProperties();
        if ( pl == null ) {
            pl = new PropertiesList();
            node.getNodeData().setProperties( pl );
        }
        pl.addProperty( new Property( REF, value, "", "xsd:string", AppliesTo.PARENT_BRANCH ) );
    }

    /**
     * The events of a list of mutations as a bracket annotation states it ({@code mutations="A123G,G468A"}, as
     * TreeTime writes it): the value is split on commas (a set's braces around the whole value are taken off
     * first), each piece trimmed. Only a piece that READS as a mutation becomes an event -- the key is anybody's,
     * and {@code mutations=3} (a count) or {@code mutations="none"} is none: a bare one ("A123G") and one with its own
     * prefix ("S:D614G") are written as they stand, nothing added (Christian, 2026-12-22: the file does not say
     * what alphabet a bare change is in, so nothing is claimed); anything else is left to the text property.
     */
    public static void addFromMutationList( final PhylogenyNode node, final String value ) {
        if ( value == null ) {
            return;
        }
        String list = value.trim();
        if ( list.startsWith( "{" ) && list.endsWith( "}" ) && ( list.length() >= 2 ) ) {
            list = list.substring( 1, list.length() - 1 );
        }
        for( final String piece : list.split( ",", -1 ) ) {
            final String m = piece.trim();
            if ( BARE.matcher( m ).matches() || PREFIXED.matcher( m ).matches() ) {
                add( node, m );
            }
        }
    }
}
