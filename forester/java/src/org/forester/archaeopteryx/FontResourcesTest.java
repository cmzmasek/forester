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

import java.awt.Font;
import java.awt.GraphicsEnvironment;
import java.io.File;
import java.nio.charset.StandardCharsets;
import java.nio.file.Files;
import java.util.Arrays;

import javax.swing.JFrame;
import javax.swing.SwingUtilities;

import org.forester.archaeopteryx.AptxUtil.GraphicsExportType;
import org.forester.phylogeny.Phylogeny;

/**
 * Tests for {@link FontResources} -- the bundled Source Sans 3 default figure font.
 *
 * <p>{@link #test()} registers the bundled faces and checks they are visible to the default-font selection and
 * resolve (no fallback), that the bundled face ships on the classpath (staged by the build's
 * {@code copy_resources}), that a program which never runs {@link Archaeopteryx#main} gets it as its default
 * (in a fresh process), and -- headful only, a no-op when headless -- that a real {@link TreePanel} exported to
 * SVG names it.
 */
public final class FontResourcesTest {

    public static void main( final String[] args ) {
        final boolean ok = test();
        System.out.println( "FontResources: " + ( ok ? "OK." : "FAILED." ) );
        System.exit( ok ? 0 : 1 );
    }

    public static boolean test() {
        FontResources.registerBundledFonts(); // idempotent; refreshes AptxUtil's available-font list
        final String[] available = AptxUtil.getAvailableFontFamiliesSorted();
        // all three bundled families must ship, register, and resolve (plain/bold/italic -> real faces)
        for( final FontResources.Preferred p : FontResources.PREFERRED ) {
            if ( FontResources.class.getResourceAsStream( FontResources.FONT_DIR + p.faces[ 0 ] ) == null ) {
                return fail( "bundled font not on the classpath: " + p.family + " -- did 'copy_resources' run?" );
            }
            if ( Arrays.binarySearch( available, p.family ) < 0 ) {
                return fail( p.family + " was not registered / not visible to AptxUtil" );
            }
            if ( !p.family.equals( new Font( p.family, Font.PLAIN, 12 ).getFamily() )
                    || !p.family.equals( new Font( p.family, Font.BOLD, 12 ).getFamily() )
                    || !p.family.equals( new Font( p.family, Font.ITALIC, 12 ).getFamily() ) ) {
                return fail( p.family + ": plain/bold/italic must resolve to the family (not a fallback)" );
            }
        }
        // the default must be the first preferred family
        if ( !FontResources.DEFAULT_FIGURE_FONT.equals( FontResources.PREFERRED[ 0 ].family )
                || !FontResources.DEFAULT_FIGURE_FONT.equals( AptxConstants.DEFAULT_FONT_CHOICES[ 0 ] ) ) {
            return fail( "DEFAULT_FONT_CHOICES[0] / PREFERRED[0] should be the bundled default font" );
        }
        // the export proof runs in the (headful) suite too: run only from main, it had failed unseen since vector
        // export began drawing text as outlines, which name no font
        final boolean fresh = freshProcessDrawsInBundledFont();
        return headfulExportUsesFont() && fresh;
    }

    /**
     * A program that never runs {@link Archaeopteryx#main} -- aptx_render, a host embedding the viewer, the test
     * suite -- must get the bundled font as its default too. That can only be seen in a NEW process: in this one
     * the default was chosen long ago, by whatever loaded {@link Configuration} first, and this test registered
     * the fonts itself above. The child loads Configuration and nothing else ({@link FreshDefault}).
     */
    private static boolean freshProcessDrawsInBundledFont() {
        try {
            final String java_bin = System.getProperty( "java.home" ) + File.separator + "bin" + File.separator + "java";
            final java.util.List<String> cmd = new java.util.ArrayList<>( Arrays.asList( java_bin, "-Djava.awt.headless=true",
                    "-cp", System.getProperty( "java.class.path" ) ) );
            if ( System.getProperty( "archaeopteryx.cache.dir" ) != null ) {
                cmd.add( 1, "-Darchaeopteryx.cache.dir=" + System.getProperty( "archaeopteryx.cache.dir" ) );
            }
            cmd.add( FreshDefault.class.getName() );
            // output to a file, not a pipe: reading a pipe blocks until the child ends, so a hung child would hang
            // the suite instead of failing at the timeout
            final File out = File.createTempFile( "aptx-fresh-default", ".txt" );
            out.deleteOnExit();
            final Process p = new ProcessBuilder( cmd ).redirectErrorStream( true ).redirectOutput( out ).start();
            if ( !p.waitFor( 60, java.util.concurrent.TimeUnit.SECONDS ) ) {
                p.destroyForcibly();
                return fail( "the fresh process did not finish within 60 s" );
            }
            final String said = new String( Files.readAllBytes( out.toPath() ), StandardCharsets.UTF_8 ).trim();
            if ( ( p.exitValue() != 0 ) || !said.startsWith( FreshDefault.PREFIX ) ) {
                return fail( "the fresh process did not report its default font (exit " + p.exitValue() + "): " + said );
            }
            final String family = said.substring( FreshDefault.PREFIX.length() ).trim();
            if ( !FontResources.DEFAULT_FIGURE_FONT.equals( family ) ) {
                return fail( "a program that never runs Archaeopteryx.main draws in '" + family + "', not the bundled '"
                        + FontResources.DEFAULT_FIGURE_FONT + "'" );
            }
            return true;
        }
        catch ( final Exception e ) {
            e.printStackTrace();
            return fail( "could not run the fresh process: " + e );
        }
    }

    /** The child of {@link #freshProcessDrawsInBundledFont()}: loads Configuration, as aptx_render does, and says
     *  which default font family it chose. Touches nothing else first. */
    static final class FreshDefault {

        static final String PREFIX = "default font family: ";

        public static void main( final String[] args ) {
            System.out.println( PREFIX + Configuration.getDefaultFontFamilyName() );
        }
    }

    /** Full tree -> SVG export must carry the bundled family as the figure font. No-op (true) when headless. */
    private static boolean headfulExportUsesFont() {
        if ( GraphicsEnvironment.isHeadless() ) {
            return true;
        }
        try {
            final Configuration conf = new Configuration(); // which registers the bundled fonts before its default
            final Phylogeny phy = Phylogeny.createInstanceFromNhxString( "((Apis,Bombus)x,(Felis,Canis)y)root" );
            final MainFrame[] mf = new MainFrame[ 1 ];
            SwingUtilities.invokeAndWait(
                    () -> mf[ 0 ] = MainFrameApplication.createInstance( new Phylogeny[] { phy }, conf, "font e2e" ) );
            final boolean[] ok = { true };
            SwingUtilities.invokeAndWait( () -> {
                try {
                    final JFrame fr = mf[ 0 ]._window;
                    fr.setSize( 1100, 800 );
                    fr.validate();
                    final MainPanel mp = mf[ 0 ].getMainPanel();
                    final TreePanel tp = mp.getCurrentTreePanel();
                    mp.getControlPanel().showWhole();
                    if ( ( tp.getWidth() < 200 ) || ( tp.getHeight() < 200 ) ) {
                        fr.dispose();
                        return; // no usable viewport in this environment
                    }
                    final String dir = System.getProperty( "java.io.tmpdir" );
                    // SVG keeps text as <text> -- once the default outlines are off -- so the figure font can be
                    // asserted by name
                    mp.getOptions().setOutlineFontsInVectorExport( false );
                    final File svgf = new File( dir, "aptx_font_tree.svg" );
                    AptxUtil.writePhylogenyToGraphicsFile( svgf.getAbsolutePath(), tp.getWidth(), tp.getHeight(), tp,
                                                           mp.getControlPanel(), GraphicsExportType.SVG, mp.getOptions() );
                    final String svg = new String( Files.readAllBytes( svgf.toPath() ), StandardCharsets.UTF_8 );
                    if ( !svg.contains( FontResources.DEFAULT_FIGURE_FONT ) ) {
                        ok[ 0 ] = false;
                        System.out.println( "  SVG does not reference the bundled figure font '"
                                + FontResources.DEFAULT_FIGURE_FONT + "'" );
                    }
                    else {
                        System.out.println( "  SVG figure font = '" + FontResources.DEFAULT_FIGURE_FONT + "' -> " + svgf );
                    }
                    // PDF (outlines) and PNG (raster) share the identical paintPhylogeny path; just confirm they
                    // render non-trivially with the font registered (text is not inspectable by name there)
                    final File pdf = new File( dir, "aptx_font_tree.pdf" ); // PDF has its own exporter path
                    PdfExporter.writePhylogenyToPdf( pdf.getAbsolutePath(), tp, tp.getWidth(), tp.getHeight(), false );
                    final File png = new File( dir, "aptx_font_tree.png" );
                    AptxUtil.writePhylogenyToGraphicsFile( png.getAbsolutePath(), tp.getWidth(), tp.getHeight(), tp,
                                                           mp.getControlPanel(), GraphicsExportType.PNG, mp.getOptions() );
                    if ( ( pdf.length() < 1000L ) || ( png.length() < 1000L ) ) {
                        ok[ 0 ] = false;
                        System.out.println( "  PDF/PNG export looks empty: pdf=" + pdf.length() + " png=" + png.length() );
                    }
                    else {
                        System.out.println( "  PDF -> " + pdf + " (" + pdf.length() + " b) ; PNG -> " + png + " ("
                                + png.length() + " b)" );
                    }
                    fr.dispose();
                }
                catch ( final Exception e ) {
                    e.printStackTrace();
                    ok[ 0 ] = TestFail.here();
                }
            } );
            return ok[ 0 ];
        }
        catch ( final Throwable t ) {
            t.printStackTrace();
            return false;
        }
    }

    private static boolean fail( final String msg ) {
        System.out.println( "  FontResources test failed: " + msg );
        return false;
    }

    private FontResourcesTest() {
    }
}
