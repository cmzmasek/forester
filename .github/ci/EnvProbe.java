import java.awt.Font;
import java.awt.GraphicsConfiguration;
import java.awt.GraphicsDevice;
import java.awt.GraphicsEnvironment;
import java.awt.Toolkit;
import java.awt.font.FontRenderContext;
import java.awt.font.LineMetrics;
import java.util.Arrays;
import java.util.List;

/**
 * Prints what a machine gives Java for drawing text and windows, so suite results from
 * different systems can be compared: headless or not, the screens, the scale, which font
 * families exist, and the measured width and ascent of the logical fonts the tests use.
 * Run as a single source file: java .github/ci/EnvProbe.java
 */
public class EnvProbe {

    public static void main( final String[] args ) {
        System.out.println( "os=" + System.getProperty( "os.name" ) + " " + System.getProperty( "os.version" ) + " "
                + System.getProperty( "os.arch" ) );
        System.out.println( "java=" + System.getProperty( "java.version" ) + " " + System.getProperty( "java.vendor" ) );
        System.out.println( "user.dir=" + System.getProperty( "user.dir" ) + " line.separator="
                + System.getProperty( "line.separator" ).replace( "\r", "\\r" ).replace( "\n", "\\n" ) );
        final boolean headless = GraphicsEnvironment.isHeadless();
        System.out.println( "headless=" + headless );
        final GraphicsEnvironment ge = GraphicsEnvironment.getLocalGraphicsEnvironment();
        if ( !headless ) {
            for( final GraphicsDevice d : ge.getScreenDevices() ) {
                final GraphicsConfiguration gc = d.getDefaultConfiguration();
                System.out.println( "screen " + d.getIDstring() + " bounds=" + gc.getBounds() + " transform="
                        + gc.getDefaultTransform() + " insets=" + Toolkit.getDefaultToolkit().getScreenInsets( gc ) );
            }
            System.out.println( "screenResolution(dpi)=" + Toolkit.getDefaultToolkit().getScreenResolution() );
        }
        final List<String> families = Arrays.asList( ge.getAvailableFontFamilyNames() );
        System.out.println( "font families: " + families.size() );
        for( final String want : new String[] { "Lucida Grande", "Helvetica", "Helvetica Neue", "Arial", "Segoe UI",
                                                "Tahoma", "DejaVu Sans", "Liberation Sans", "Noto Sans", "Verdana",
                                                "Courier New", "Menlo" } ) {
            System.out.println( "  has " + want + ": " + families.contains( want ) );
        }
        final FontRenderContext frac = new FontRenderContext( null, true, true );
        final FontRenderContext grid = new FontRenderContext( null, true, false );
        final String s = "Ochlerotatus scapularis flavivirus";
        for( final String fam : new String[] { Font.DIALOG, Font.SANS_SERIF, Font.SERIF, Font.MONOSPACED } ) {
            for( final int size : new int[] { 6, 9, 12 } ) {
                final Font f = new Font( fam, Font.PLAIN, size );
                final LineMetrics lm = f.getLineMetrics( "Ag", frac );
                System.out.printf( "  %-10s %2d  frac=%8.3f  grid=%8.3f  ascent=%6.3f descent=%6.3f%n", fam, size,
                                   f.getStringBounds( s, frac ).getWidth(), f.getStringBounds( s, grid ).getWidth(),
                                   lm.getAscent(), lm.getDescent() );
            }
        }
    }
}
