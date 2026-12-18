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

import javax.swing.SwingUtilities;

import org.forester.phylogeny.Phylogeny;

/**
 * Integration test for the control-panel font-size slider that replaced the "Font Size" menu, and for the
 * single-source-of-truth {@link TreeFontSet} user-size API. Builds a real {@link MainFrame} (needs FlatLaf
 * + a toolkit) and exercises both directions: the {@code TreeFontSet} size methods, and that the slider
 * reflects the size (sync) and applies it (apply). A no-op when headless, like the other GUI tests here.
 */
public final class FontSizeControlTest {

    public static boolean test() {
        if ( GraphicsEnvironment.isHeadless() ) {
            return true; // GUI integration test; needs a toolkit + FlatLaf
        }
        try {
            final Phylogeny phy = Phylogeny.createInstanceFromNhxString( "((Apis,Bombus)x,(Felis,Canis)y)root" );
            final Configuration conf = new Configuration();
            final MainFrame[] mf = new MainFrame[ 1 ];
            SwingUtilities.invokeAndWait(
                    () -> mf[ 0 ] = MainFrameApplication.createInstance( new Phylogeny[] { phy }, conf, "font size test" ) );
            final boolean[] ok = { true };
            SwingUtilities.invokeAndWait( () -> {
                final TreeFontSet tfs = mf[ 0 ].getMainPanel().getTreeFontSet();
                final ControlPanel cp = mf[ 0 ].getMainPanel().getControlPanel();

                // the default is the tuned base size; small font is large minus 2
                if ( tfs.getUserFontSize() != AptxConstants.DEFAULT_TREE_FONT_SIZE ) {
                    ok[ 0 ] = false;
                    System.out.println( "  default user font size wrong: " + tfs.getUserFontSize() );
                }
                // setUserFontSize re-derives large/small coherently (the single source of truth)
                tfs.setUserFontSize( 18 );
                if ( ( tfs.getUserFontSize() != 18 ) || ( tfs.getLargeFont().getSize() != 18 )
                        || ( tfs.getSmallFont().getSize() != 16 ) ) {
                    ok[ 0 ] = false;
                    System.out.println( "  setUserFontSize(18) -> large/small wrong: " + tfs.getLargeFont().getSize()
                            + "/" + tfs.getSmallFont().getSize() );
                }
                // increase/decrease step by 1
                tfs.increaseUserFontSize();
                tfs.decreaseUserFontSize();
                if ( tfs.getUserFontSize() != 18 ) {
                    ok[ 0 ] = false;
                    System.out.println( "  increase/decrease did not round-trip: " + tfs.getUserFontSize() );
                }
                // clamping to the slider bounds
                tfs.setUserFontSize( 10000 );
                if ( tfs.getUserFontSize() != TreeFontSet.MAX_FONT_SIZE ) {
                    ok[ 0 ] = false;
                    System.out.println( "  upper clamp failed: " + tfs.getUserFontSize() );
                }
                tfs.setUserFontSize( -9 );
                if ( tfs.getUserFontSize() != TreeFontSet.MIN_FONT_SIZE ) {
                    ok[ 0 ] = false;
                    System.out.println( "  lower clamp failed: " + tfs.getUserFontSize() );
                }
                // sync: the slider tracks the user size
                tfs.setUserFontSize( 14 );
                cp.updateFontSizeSlider();
                if ( cp.getFontSizeSliderValue() != 14 ) {
                    ok[ 0 ] = false;
                    System.out.println( "  slider did not sync to the user size: " + cp.getFontSizeSliderValue() );
                }
                // apply: moving the slider sets the user size (the change-listener path, incl. the re-entry guard)
                cp.setFontSizeSliderValue( 9 );
                if ( tfs.getUserFontSize() != 9 ) {
                    ok[ 0 ] = false;
                    System.out.println( "  slider did not apply the size: " + tfs.getUserFontSize() );
                }
                // WHILE the slider is dragged the size follows it, every size passed (Christian, 2026-12-18) -- the
                // tree's own font and the layout, not only the label; the release at the end applies nothing twice
                final javax.swing.JSlider slider = cp.fontSizeSliderForTest();
                slider.setValueIsAdjusting( true );
                final int applies = cp.fontSizeAppliesForTest();
                for( final int size : new int[] { 10, 11, 13, 16 } ) {
                    slider.setValue( size );
                    if ( !slider.getValueIsAdjusting() || ( tfs.getUserFontSize() != size ) || ( tfs.getLargeFont().getSize() != size ) ) {
                        ok[ 0 ] = false;
                        System.out.println( "  dragged to " + size + ", the tree's font is " + tfs.getUserFontSize() + " / "
                                + tfs.getLargeFont().getSize() );
                    }
                }
                slider.setValueIsAdjusting( false );
                if ( ( tfs.getUserFontSize() != 16 ) || ( cp.fontSizeAppliesForTest() != ( applies + 4 ) ) ) {
                    ok[ 0 ] = false;
                    System.out.println( "  the release applies nothing again: " + ( cp.fontSizeAppliesForTest() - applies ) + " applies for 4 sizes" );
                }
                // and a click on the track after it (no drag) applies as before, the same size too (a re-fit)
                cp.setFontSizeSliderValue( 9 );
                cp.setFontSizeSliderValue( 16 );
                if ( ( tfs.getUserFontSize() != 16 ) || ( cp.fontSizeAppliesForTest() != ( applies + 6 ) ) ) {
                    ok[ 0 ] = false;
                    System.out.println( "  a later click on the size the drag ended on is applied: " + ( cp.fontSizeAppliesForTest() - applies ) );
                }
                // a size clicked, changed elsewhere, and clicked again is applied again: only a drag's own release is skipped
                cp.setFontSizeSliderValue( 12 );
                tfs.setUserFontSize( 20 );
                cp.updateFontSizeSlider();
                cp.setFontSizeSliderValue( 12 );
                if ( ( cp.getFontSizeSliderValue() != 12 ) || ( tfs.getUserFontSize() != 12 ) ) {
                    ok[ 0 ] = false;
                    System.out.println( "  a size clicked a second time is applied: " + tfs.getUserFontSize() );
                }
                cp.setFontSizeSliderValue( 9 );
                // ---- the NODE-SIZE slider, directly below: same shape, on Options.defaultNodeShapeSize ----
                mf[ 0 ].getOptions().setDefaultNodeShapeSize( (short) 7 );
                cp.updateNodeSizeSlider();
                if ( cp.getNodeSizeSliderValue() != 7 ) {
                    ok[ 0 ] = false;
                    System.out.println( "  node slider did not sync from Options: " + cp.getNodeSizeSliderValue() );
                }
                cp.setNodeSizeSliderValue( 12 );
                if ( mf[ 0 ].getOptions().getDefaultNodeShapeSize() != 12 ) {
                    ok[ 0 ] = false;
                    System.out.println( "  node slider did not apply the size: "
                            + mf[ 0 ].getOptions().getDefaultNodeShapeSize() );
                }
                // A value set from Settings (range 0..100) beyond the slider's everyday range must be SHOWN, not
                // silently clamped -- a clamped slider would misreport the size and change it on the next touch.
                mf[ 0 ].getOptions().setDefaultNodeShapeSize( (short) 40 );
                cp.updateNodeSizeSlider();
                if ( cp.getNodeSizeSliderValue() != 40 ) {
                    ok[ 0 ] = false;
                    System.out.println( "  node slider must stretch to show an out-of-range value, got "
                            + cp.getNodeSizeSliderValue() );
                }
                if ( mf[ 0 ].getOptions().getDefaultNodeShapeSize() != 40 ) {
                    ok[ 0 ] = false;
                    System.out.println( "  ...without changing it: " + mf[ 0 ].getOptions().getDefaultNodeShapeSize() );
                }
            } );
            ok[ 0 ] &= slowDragWaits( mf[ 0 ] );
            SwingUtilities.invokeAndWait( () -> mf[ 0 ].dispose() );
            return ok[ 0 ];
        }
        catch ( final Throwable e ) {
            e.printStackTrace();
            return false;
        }
    }

    /**
     * The bound in time (Christian, 2026-12-18, "the time bound, about 150 ms a step"): once a step of a drag took
     * longer than the limit, the rest of THAT drag moves the label only and the tree follows on release; a step at the
     * limit does not count, and the next drag tries again. Driven by a clock of its own, one event-thread step per
     * slider step, as a drag's mouse events are (the timing comes in after the step's paint).
     */
    private static boolean slowDragWaits( final MainFrame mf ) throws Exception {
        final boolean[] ok = { true };
        final ControlPanel cp = mf.getMainPanel().getControlPanel();
        final TreeFontSet tfs = mf.getMainPanel().getTreeFontSet();
        final javax.swing.JSlider slider = cp.fontSizeSliderForTest();
        final long[] now = { 0 }, per_read = { 0 };
        final int limit = ControlPanel.FONT_DRAG_STEP_LIMIT_MS;
        // every reading of the clock is per_read later than the one before: a step (two readings) takes per_read
        SwingUtilities.invokeAndWait( () -> { cp.setFontStepClockForTest( () -> now[ 0 ] += per_read[ 0 ] ); cp.setFontSizeSliderValue( 9 ); } );
        // 1. steps AT the limit: the tree follows all the way
        per_read[ 0 ] = limit * 1000000L;
        SwingUtilities.invokeAndWait( () -> slider.setValueIsAdjusting( true ) );
        for( final int size : new int[] { 10, 11, 12 } ) {
            SwingUtilities.invokeAndWait( () -> slider.setValue( size ) );
            SwingUtilities.invokeAndWait( () -> ok[ 0 ] &= check( ( tfs.getUserFontSize() == size ) && !cp.fontDragWaitsForTest(),
                                                              "a step of exactly the limit keeps the tree following, at " + size + " got " + tfs.getUserFontSize() ) );
        }
        SwingUtilities.invokeAndWait( () -> slider.setValueIsAdjusting( false ) );
        // 2. a step a millisecond over it: that step is applied, the next ones move the label only
        per_read[ 0 ] = ( limit + 1 ) * 1000000L;
        SwingUtilities.invokeAndWait( () -> slider.setValueIsAdjusting( true ) );
        SwingUtilities.invokeAndWait( () -> slider.setValue( 14 ) );
        SwingUtilities.invokeAndWait( () -> ok[ 0 ] &= check( ( tfs.getUserFontSize() == 14 ) && cp.fontDragWaitsForTest(), "the slow step itself is applied, and the drag then waits" ) );
        final int applies = cp.fontSizeAppliesForTest();
        for( final int size : new int[] { 15, 17, 20 } ) {
            SwingUtilities.invokeAndWait( () -> slider.setValue( size ) );
            SwingUtilities.invokeAndWait( () -> ok[ 0 ] &= check( ( tfs.getUserFontSize() == 14 ) && ( cp.getFontSizeSliderValue() == size ) && ( cp.fontSizeAppliesForTest() == applies ),
                                                              "after a slow step the tree waits, at " + size + " got " + tfs.getUserFontSize() ) );
        }
        // ... and the release brings the tree to where the knob was let go
        SwingUtilities.invokeAndWait( () -> slider.setValueIsAdjusting( false ) );
        SwingUtilities.invokeAndWait( () -> ok[ 0 ] &= check( ( tfs.getUserFontSize() == 20 ) && ( tfs.getLargeFont().getSize() == 20 ) && !cp.fontDragWaitsForTest()
                && ( cp.fontSizeAppliesForTest() == ( applies + 1 ) ), "the release applies the size the knob was let go on, once: " + tfs.getUserFontSize() ) );
        // 3. the next drag tries again: its first step is applied although the last drag was slow
        SwingUtilities.invokeAndWait( () -> slider.setValueIsAdjusting( true ) );
        SwingUtilities.invokeAndWait( () -> slider.setValue( 16 ) );
        SwingUtilities.invokeAndWait( () -> ok[ 0 ] &= check( tfs.getUserFontSize() == 16, "a new drag follows again, got " + tfs.getUserFontSize() ) );
        // 4. waiting, then let go ON the size already shown: nothing is applied again, and nothing is left waiting
        SwingUtilities.invokeAndWait( () -> slider.setValue( 18 ) );
        SwingUtilities.invokeAndWait( () -> slider.setValue( 16 ) );
        final int before = cp.fontSizeAppliesForTest();
        SwingUtilities.invokeAndWait( () -> slider.setValueIsAdjusting( false ) );
        SwingUtilities.invokeAndWait( () -> ok[ 0 ] &= check( ( tfs.getUserFontSize() == 16 ) && ( cp.fontSizeAppliesForTest() == before ) && !cp.fontDragWaitsForTest(),
                                                          "let go on the size on screen: nothing to apply" ) );
        // 5. a slow step's timing that comes in after its drag ended is not held against the next drag
        SwingUtilities.invokeAndWait( () -> { slider.setValueIsAdjusting( true ); slider.setValue( 11 ); slider.setValueIsAdjusting( false );
            slider.setValueIsAdjusting( true ); } );
        SwingUtilities.invokeAndWait( () -> ok[ 0 ] &= check( !cp.fontDragWaitsForTest(), "a timing from the drag before does not stop this one" ) );
        // 6. clicks (no drag) are applied however slow they are
        SwingUtilities.invokeAndWait( () -> slider.setValueIsAdjusting( false ) );
        for( final int size : new int[] { 13, 19 } ) {
            SwingUtilities.invokeAndWait( () -> cp.setFontSizeSliderValue( size ) );
            SwingUtilities.invokeAndWait( () -> ok[ 0 ] &= check( tfs.getUserFontSize() == size, "a click is applied whatever it costs, got " + tfs.getUserFontSize() ) );
        }
        // 7. the bound in tips (Christian, same day): a tree with MORE tips than the bound is never followed, however
        // fast its steps; one with exactly as many is. The fixture has 4 tips.
        per_read[ 0 ] = 0;
        // (read from the panel: a constant is compiled INTO this class, where a changed one would never show)
        ok[ 0 ] &= check( ( cp.fontDragMaxTipsForTest() == 20000 ) && ( limit == 150 ), "the bounds are 20,000 tips and 150 ms, got "
                + cp.fontDragMaxTipsForTest() + " / " + limit );
        for( final int bound : new int[] { 3, 4 } ) {
            final boolean follows = bound >= 4;
            SwingUtilities.invokeAndWait( () -> { cp.setFontDragMaxTipsForTest( bound ); cp.setFontSizeSliderValue( 9 ); slider.setValueIsAdjusting( true ); } );
            for( final int size : new int[] { 12, 15 } ) {
                SwingUtilities.invokeAndWait( () -> slider.setValue( size ) );
                SwingUtilities.invokeAndWait( () -> ok[ 0 ] &= check( ( tfs.getUserFontSize() == ( follows ? size : 9 ) ) && ( cp.getFontSizeSliderValue() == size ),
                                                                  "4 tips, a bound of " + bound + ": at " + size + " the tree has " + tfs.getUserFontSize() ) );
            }
            SwingUtilities.invokeAndWait( () -> slider.setValueIsAdjusting( false ) );
            SwingUtilities.invokeAndWait( () -> ok[ 0 ] &= check( tfs.getUserFontSize() == 15, "the release applies whatever the bound, got " + tfs.getUserFontSize() ) );
        }
        SwingUtilities.invokeAndWait( () -> { cp.setFontDragMaxTipsForTest( 0 ); cp.setFontStepClockForTest( null ); } );
        ok[ 0 ] &= check( cp.fontDragMaxTipsForTest() == 20000, "the shipped bound is back" );
        return ok[ 0 ];
    }

    private static boolean check( final boolean condition, final String message ) {
        if ( !condition ) {
            System.out.println( "  " + message );
        }
        return condition;
    }

    public static void main( final String[] args ) {
        System.out.println( test() ? "FontSizeControl: OK." : "FontSizeControl: FAILED." );
    }

    private FontSizeControlTest() {
    }
}
