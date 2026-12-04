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

import java.awt.GraphicsEnvironment;
import java.io.File;
import java.util.function.Function;

import org.forester.phylogeny.Phylogeny;

/**
 * aptx_render and the figure saved with a tree ({@code aptx:figure}), through {@link FigureRenderer#render} as
 * aptx_render calls it, looking at the panel just before it is exported:
 * <ul>
 * <li>the saved figure is applied, its LAYOUT included (forced rectangular before) -- every key it sets reaches the
 * render;</li>
 * <li>a flag given wins over it: -style, -labels, -phylogram, -color, -support;</li>
 * <li>-nofigure ({@link FigureRenderer.Spec#use_figure} false) renders exactly what the tree without its figure renders
 * (the demo pair saved-figure[-none].xml), and leaves the caller's tree its figure;</li>
 * <li>without a figure, the documented defaults: rectangular;</li>
 * <li>the report names what the figure sets, and nothing when there is none.</li>
 * </ul>
 * Headful (the render builds the real panel); a green no-op when headless.
 */
public final class AptxRenderFigureTest {

    public static void main( final String[] args ) {
        final boolean ok = test();
        System.out.println( "AptxRenderFigure: " + ( ok ? "OK." : "FAILED." ) );
        System.exit( ok ? 0 : 1 );
    }

    public static boolean test() {
        if ( GraphicsEnvironment.isHeadless() ) {
            return true;
        }
        try {
            boolean ok = true;
            final Phylogeny boxes = read( "clade-boxes.xml" ); // layout=UNROOTED, colorby=vipr:Host, genus boxes
            // (1) the saved figure, its layout included
            FigureSpec seen = render( boxes, new FigureRenderer.Spec() );
            ok &= check( "UNROOTED".equals( seen.get( "layout" ) ), "the saved layout (unrooted) must be applied, got "
                    + seen.get( "layout" ) );
            ok &= check( "vipr:Host".equals( seen.get( "colorby" ) ), "the saved Color by must be applied, got "
                    + seen.get( "colorby" ) );
            ok &= check( ( seen.get( "cladelevels" ) != null ) && seen.get( "cladelevels" ).startsWith( "genus" ),
                         "the saved clade boxes must be applied, got " + seen.get( "cladelevels" ) );
            // (2) -style wins
            final FigureRenderer.Spec rect = new FigureRenderer.Spec();
            rect.style = FigureRenderer.Style.RECTANGULAR;
            seen = render( boxes, rect );
            ok &= check( "RECTANGULAR".equals( seen.get( "layout" ) ) && "vipr:Host".equals( seen.get( "colorby" ) ),
                         "-style wins over the saved layout, the rest of the figure stays: " + seen.get( "layout" ) + ", "
                                 + seen.get( "colorby" ) );
            // (3) -nofigure
            final FigureRenderer.Spec bare = new FigureRenderer.Spec();
            bare.use_figure = false;
            seen = render( boxes, bare );
            ok &= check( "RECTANGULAR".equals( seen.get( "layout" ) ) && ( ( seen.get( "cladelevels" ) == null )
                    || seen.get( "cladelevels" ).isEmpty() ),
                         "-nofigure renders from the documented defaults: rectangular, no clade boxes; got "
                                 + seen.get( "layout" ) + ", " + seen.get( "cladelevels" ) );
            ok &= check( FigureSpec.readFrom( boxes ) != null, "-nofigure must leave the caller's tree its figure" );
            final Phylogeny saved = read( "saved-figure.xml" );
            final Phylogeny none = read( "saved-figure-none.xml" );
            final String twin = render( none, new FigureRenderer.Spec() ).toPropertyValue();
            final String ignored = render( saved, bare ).toPropertyValue();
            ok &= check( twin.equals( ignored ), "-nofigure must render what the tree without its figure renders:\n    "
                    + ignored + "\n vs " + twin );
            ok &= check( "RECTANGULAR".equals( render( none, new FigureRenderer.Spec() ).get( "layout" ) ),
                         "without a figure the layout is the documented default, rectangular" );
            // (4) every key a saved figure sets reaches the render as the WINDOW shows it for the same file (an older
            // file's value can read differently once applied -- a clade level without a style takes the mode's)
            for( final String name : new String[] { "saved-figure.xml", "clade-boxes.xml", "clade-boxes-with-brackets.xml" } ) {
                final FigureSpec asked = FigureSpec.readFrom( read( name ) );
                final FigureSpec window = window( read( name ) );
                final FigureSpec got = render( read( name ), new FigureRenderer.Spec() );
                for( final String key : asked.toPropertyValue().split( ";" ) ) {
                    final int eq = key.indexOf( '=' );
                    if ( eq < 0 ) {
                        continue; // the version field
                    }
                    final String k = key.substring( 0, eq );
                    ok &= check( ( window.get( k ) != null ) && window.get( k ).equals( got.get( k ) ), name + ": the figure's "
                            + k + "=" + asked.get( k ) + " must reach the render as the window shows it (" + window.get( k )
                            + "), got " + got.get( k ) );
                }
            }
            // (5) each flag wins over a figure that says otherwise
            final Phylogeny flagged = read( "clade-boxes.xml" );
            FigureSpec.writeToTree( flagged, FigureSpec.parse(
                    "v1;layout=CIRCULAR;labeldirection=HORIZONTAL;displaytype=CLADOGRAM;colorby=;show.WRITE_CONFIDENCE_VALUES=false" ) );
            final FigureRenderer.Spec flags = new FigureRenderer.Spec();
            flags.style = FigureRenderer.Style.UNROOTED;
            flags.label_direction = Options.NODE_LABEL_DIRECTION.RADIAL;
            flags.phylogram = Boolean.TRUE;
            flags.color_by_ref = "vipr:Host";
            flags.support = true;
            final Object[] direction = { null };
            seen = render( flagged, flags, tp -> {
                direction[ 0 ] = tp.getOptions().getNodeLabelDirection();
                return FigureSpec.capture( tp );
            } );
            ok &= check( "UNROOTED".equals( seen.get( "layout" ) ), "-style wins over the figure's layout, got "
                    + seen.get( "layout" ) );
            ok &= check( direction[ 0 ] == Options.NODE_LABEL_DIRECTION.RADIAL, "-labels wins over the figure's "
                    + "label direction, got " + direction[ 0 ] );
            ok &= check( !"CLADOGRAM".equals( seen.get( "displaytype" ) ), "-phylogram wins over the figure's cladogram, "
                    + "got " + seen.get( "displaytype" ) );
            ok &= check( "vipr:Host".equals( seen.get( "colorby" ) ), "-color wins over the figure's Color by off, got "
                    + seen.get( "colorby" ) );
            ok &= check( "true".equals( seen.get( "show.WRITE_CONFIDENCE_VALUES" ) ), "-support wins over the figure's "
                    + "support values off, got " + seen.get( "show.WRITE_CONFIDENCE_VALUES" ) );
            // (5b) -color=none: no colouring -- over the load-time auto-colour, and over a figure's Color by
            final Phylogeny plain = read( "clade-boxes.xml" );
            FigureSpec.writeToTree( plain, FigureSpec.parse( "v1;layout=RECTANGULAR" ) ); // no colorby key: auto-colour picks
            seen = render( plain, new FigureRenderer.Spec(), FigureSpec::capture );
            ok &= check( ( seen.get( "colorby" ) != null ) && !seen.get( "colorby" ).isEmpty(), "precondition: without a flag "
                    + "the render is coloured by a field the program picks, got \"" + seen.get( "colorby" ) + "\"" );
            final FigureRenderer.Spec uncoloured = new FigureRenderer.Spec();
            uncoloured.color_by_ref = "none";
            seen = render( plain, uncoloured, FigureSpec::capture );
            ok &= check( "".equals( seen.get( "colorby" ) ), "-color=none must leave the render uncoloured, got \""
                    + seen.get( "colorby" ) + "\"" );
            uncoloured.color_by_ref = " NONE ";
            seen = render( read( "clade-boxes.xml" ), uncoloured, FigureSpec::capture ); // its figure says colorby=vipr:Host
            ok &= check( "".equals( seen.get( "colorby" ) ), "-color=none wins over the figure's Color by (and is read "
                    + "whatever its case), got \"" + seen.get( "colorby" ) + "\"" );
            // (6) the report
            final String said = FigureRenderer.figureSummary( read( "clade-boxes.xml" ) );
            ok &= check( ( said != null ) && said.contains( "layout unrooted" ) && said.contains( "Color by vipr:Host" )
                    && said.contains( "1 clade level" ), "the report must name what the figure sets, got: " + said );
            ok &= check( FigureRenderer.figureSummary( none ) == null, "no report without a figure, got: "
                    + FigureRenderer.figureSummary( none ) );
            return ok;
        }
        catch ( final Exception e ) {
            e.printStackTrace();
            return check( false, "unexpected " + e );
        }
        finally {
            FigureRenderer.inspectBeforeExportForTest( null );
        }
    }

    /** The figure the window shows for {@code phy} once its tab has opened (load-time offers silenced, as in a render). */
    private static FigureSpec window( final Phylogeny phy ) throws Exception {
        final FigureSpec[] seen = { null };
        javax.swing.SwingUtilities.invokeAndWait( () -> {
            final boolean was = MainFrame.isRenderingOnly();
            MainFrame mf = null;
            try {
                MainFrame.setRenderingOnly( true );
                mf = MainFrameApplication.createInstance( new Phylogeny[] { phy }, new Configuration(), "window" );
                seen[ 0 ] = FigureSpec.capture( mf.getMainPanel().getCurrentTreePanel() );
            }
            finally {
                if ( mf != null ) {
                    mf.dispose();
                }
                MainFrame.setRenderingOnly( was );
            }
        } );
        return seen[ 0 ];
    }

    private static Phylogeny read( final String demo ) throws Exception {
        return FigureRenderer.readTrees( new File( System.getProperty( "user.dir" ), "forester/demo/" + demo ) )[ 0 ];
    }

    /** The figure the render's panel shows just before it is exported. */
    private static FigureSpec render( final Phylogeny phy, final FigureRenderer.Spec spec ) throws Exception {
        return render( phy, spec, FigureSpec::capture );
    }

    private static FigureSpec render( final Phylogeny phy, final FigureRenderer.Spec spec,
                                      final Function<TreePanel, FigureSpec> look ) throws Exception {
        final FigureSpec[] seen = { null };
        FigureRenderer.inspectBeforeExportForTest( tp -> seen[ 0 ] = look.apply( tp ) );
        final File out = File.createTempFile( "aptx-render-figure-", ".png" );
        out.deleteOnExit();
        spec.size = "60x40mm";
        spec.dpi = 72;
        FigureRenderer.render( phy, out, spec );
        out.delete();
        if ( seen[ 0 ] == null ) {
            throw new IllegalStateException( "the render never reached its export" );
        }
        return seen[ 0 ];
    }

    private static boolean check( final boolean condition, final String message ) {
        if ( !condition ) {
            System.out.println( "  [AptxRenderFigureTest] " + message );
        }
        return condition;
    }

    private AptxRenderFigureTest() {
    }
}
