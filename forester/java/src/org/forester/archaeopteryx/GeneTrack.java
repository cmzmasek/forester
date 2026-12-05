// The gene track's drawing rules that need no panel: the arrow, the colours, where a click goes.
//
// FORESTER -- software libraries and applications
// for evolutionary biology research and applications.
//
// Copyright (C) 2026 Christian M. Zmasek
// All rights reserved
//
// This library is free software; you can redistribute it and/or
// modify it under the terms of the GNU Lesser General Public
// License as published by the Free Software Foundation; either
// version 2.1 of the License, or (at your option) any later version.
//
// This library is distributed in the hope that it will be useful,
// but WITHOUT ANY WARRANTY; without even the implied warranty of
// MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE. See the GNU
// Lesser General Public License for more details.
//
// You should have received a copy of the GNU Lesser General Public
// License along with this library; if not, write to the Free Software
// Foundation, Inc., 51 Franklin St, Fifth Floor, Boston, MA 02110-1301, USA

package org.forester.archaeopteryx;

import java.awt.Color;
import java.awt.geom.Path2D;
import java.io.UnsupportedEncodingException;
import java.net.URLEncoder;
import java.util.Locale;

import org.forester.archaeopteryx.GeneRegions.Gene;

/**
 * The gene track (genome regions) as it is DRAWN, as far as that needs no panel -- ported from Archaeopteryx.js
 * ({@code forester.geneArrowPath}, {@code geneReference}, the track's constants in archaeopteryx.js) so both programs
 * draw one file alike. The model is {@link GeneRegions}; the panel ({@code TreePanel}) lays the rows beside the tips.
 * <p>
 * Each gene is an ARROW pointing by strand, coloured by family; a row whose anchor gene is on the minus strand is
 * mirrored, so the anchor points right in every row and gene order compares across genomes.
 */
final class GeneTrack {

    /** Px from the labels (and the domain track) to the track's start, rectangular. */
    static final int    START_GAP        = 20;
    /** Px kept free past the track. */
    static final int    END_GAP          = 10;
    /** Px from the label ring / the tip's label to the track, radial layouts. */
    static final int    RADIAL_GAP       = 4;
    /** Drawn length over reserved length. */
    static final double SCALE_HEADROOM   = 0.9;
    /** The bar that marks a contig end, px wide. */
    static final double CAP_W            = 1.5;
    /** A lane of two is never thinner, px. */
    static final double LANE_MIN_H       = 3;
    /** The track's own scale bar aims at this length, px. */
    static final double KB_BAR_TARGET_PX = 80;
    /** The initial track width as a share of the viewport's. */
    static final double WIDTH_VIEWPORT_FRACTION = 0.25;
    /** The backbone: the same in both themes and in exports. */
    static final Color  BACKBONE_COLOR   = new Color( 100, 100, 100 );
    /** A family met in one genome only. */
    static final Color  SINGLETON_COLOR  = new Color( 0x9e9e9e );
    /** A gene with no family at all. */
    static final Color  NO_FAMILY_COLOR  = new Color( 0xcfcfcf );
    static final String BVBRC_FEATURE    = "https://www.bv-brc.org/view/Feature/";
    static final String NCBI_PROTEIN     = "https://www.ncbi.nlm.nih.gov/protein/";
    /** The anchor settings that are no family. */
    static final String ANCHOR_AUTO      = "auto";
    static final String ANCHOR_NONE      = "none";

    /** What names the genes. */
    enum LabelMode {
        NONE( "None" ), GENES( "On the genes" ), LEGEND( "In a legend" );

        private final String _title;

        LabelMode( final String title ) {
            _title = title;
        }

        @Override
        public String toString() {
            return _title;
        }

        /** By the figure's word ("none", "genes", "legend"), or null. */
        static LabelMode of( final String s ) {
            if ( s != null ) {
                for( final LabelMode m : values() ) {
                    if ( m.name().equalsIgnoreCase( s.trim() ) ) {
                        return m;
                    }
                }
            }
            return null;
        }
    }

    private GeneTrack() {
    }

    /**
     * The arrow: a box whose leading end tapers to a point in the strand's direction, the head half the height long;
     * a gene shorter than the head is a triangle and still shows its direction. Null for a degenerate box.
     *
     * @param dir +1 points right, -1 left
     */
    static Path2D.Double arrow( final double x, final double y, final double w, final double h, final int dir ) {
        if ( !finite( x ) || !finite( y ) || !( w > 0 ) || !finite( w ) || !( h > 0 ) || !finite( h ) ) {
            return null;
        }
        final double head = Math.min( h / 2, w );
        final double body = w - head;
        final double hh = h / 2;
        final Path2D.Double p = new Path2D.Double();
        if ( dir < 0 ) { // the point on the left
            p.moveTo( x + w, y );
            p.lineTo( x + head, y );
            p.lineTo( x, y + hh );
            p.lineTo( x + head, y + h );
            p.lineTo( x + w, y + h );
        }
        else {
            p.moveTo( x, y );
            p.lineTo( x + body, y );
            p.lineTo( x + w, y + hh );
            p.lineTo( x + body, y + h );
            p.lineTo( x, y + h );
        }
        p.closePath();
        return p;
    }

    private static boolean finite( final double v ) {
        return !Double.isNaN( v ) && !Double.isInfinite( v );
    }

    /** What a gene is called where there is room for one word: its symbol, else its gene name, else "". */
    static String label( final Gene g ) {
        return !g.symbol.isEmpty() ? g.symbol : g.gene_name;
    }

    /**
     * Where a click on a gene goes: its BV-BRC feature page for a BV-BRC / PATRIC accession ({@code fig|...}), NCBI's
     * protein page for a GenBank / RefSeq / UniProt-sourced one; nowhere otherwise (an unknown source is never
     * guessed).
     *
     * @return { url, site }, or null
     */
    static String[] reference( final Gene gene ) {
        if ( ( gene == null ) || ( gene.accession_value == null ) ) {
            return null;
        }
        final String v = gene.accession_value.trim();
        final String src = ( gene.accession_source == null ) ? "" : gene.accession_source.toLowerCase( Locale.ROOT );
        if ( v.isEmpty() ) {
            return null;
        }
        if ( v.startsWith( "fig|" ) || src.matches( ".*(bv-?brc|patric).*" ) ) {
            return new String[] { BVBRC_FEATURE + encode( v ).replace( "%7C", "|" ), "BV-BRC" };
        }
        if ( src.matches( ".*(ncbi|genbank|refseq|uniprot).*" ) ) {
            return new String[] { NCBI_PROTEIN + encode( v ), "NCBI" };
        }
        return null;
    }

    /** As JavaScript's encodeURIComponent: UTF-8, a space is %20, and - _ . ! ~ * ' ( ) stay. */
    static String encode( final String s ) {
        try {
            return URLEncoder.encode( s, "UTF-8" ).replace( "+", "%20" ).replace( "%21", "!" ).replace( "%27", "'" )
                    .replace( "%28", "(" ).replace( "%29", ")" ).replace( "%7E", "~" );
        }
        catch ( final UnsupportedEncodingException e ) {
            throw new IllegalStateException( e ); // UTF-8 is always there
        }
    }

    /** The arrow's outline: its fill, each channel 30% darker. */
    static Color outline( final Color fill ) {
        return new Color( (int) Math.round( fill.getRed() * 0.7 ), (int) Math.round( fill.getGreen() * 0.7 ),
                          (int) Math.round( fill.getBlue() * 0.7 ) );
    }

    /** The ink a name is written in on its arrow: near-black on a light fill, white on a dark one. */
    static Color labelInk( final Color fill ) {
        final double lum = ( ( 0.2126 * fill.getRed() ) + ( 0.7152 * fill.getGreen() ) + ( 0.0722 * fill.getBlue() ) ) / 255;
        return ( lum > 0.55 ) ? new Color( 0x141a1d ) : Color.WHITE;
    }

    /** What the hover card says of a gene, one fact a line. */
    static String readout( final Gene g, final String family, final String tip, final boolean flipped ) {
        final String name = label( g );
        final String title = !name.isEmpty() ? name : ( !g.product.isEmpty() ? g.product : "(unnamed)" );
        final StringBuilder sb = new StringBuilder( "Gene: " ).append( title );
        if ( !g.product.isEmpty() && !g.product.equals( title ) ) {
            sb.append( "\nProduct: " ).append( g.product );
        }
        if ( family != null ) {
            sb.append( "\nFamily: " ).append( family );
        }
        sb.append( "\nLocation: " ).append( GeneRegions.geneLocationText( g ) ).append( flipped ? " (the row is mirrored)" : "" );
        sb.append( "\nLength: " ).append( String.format( Locale.US, "%,d", g.length() ) ).append( " bp" );
        if ( ( tip != null ) && !tip.isEmpty() ) {
            sb.append( "\nTip: " ).append( tip );
        }
        if ( g.accession_value != null ) {
            sb.append( "\nAccession" ).append( ( ( g.accession_source != null ) && !g.accession_source.isEmpty() )
                    ? ( " [" + g.accession_source + "]" ) : "" ).append( ": " ).append( g.accession_value );
        }
        final String[] ref = reference( g );
        if ( ref != null ) {
            sb.append( "\nClick: the " ).append( ref[ 1 ] ).append( " entry" );
        }
        return sb.toString();
    }
}
