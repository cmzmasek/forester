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

package org.forester.archaeopteryx.util;

import java.awt.event.ActionEvent;
import java.awt.event.ActionListener;
import java.awt.event.MouseEvent;
import java.awt.event.MouseListener;

import javax.swing.Action;
import javax.swing.Icon;
import javax.swing.JButton;
import javax.swing.Timer;

public final class TypomaticJButton extends JButton implements ActionListener, MouseListener {

    private static final long serialVersionUID = 7435606927739361980L;
    private boolean           pressed          = false;
    private boolean           repeat_enabled   = true;
    private boolean           firing_repeat    = false;
    private boolean           handling_mouse   = false;
    private Timer             timer            = null;
    private int               initial_delay    = 600;
    private int               delay            = 200;
    private int               modifiers        = 0;

    public TypomaticJButton() {
        super();
        init();
    }

    public TypomaticJButton( final Action a ) {
        super( a );
        init();
    }

    public TypomaticJButton( final Icon icon ) {
        super( icon );
        init();
    }

    public TypomaticJButton( final String text ) {
        super( text );
        init();
    }

    public TypomaticJButton( final String text, final Icon icon ) {
        super( text, icon );
        init();
    }

    @Override
    final public void actionPerformed( final ActionEvent ae ) {
        if ( ae.getSource() == timer ) {
            final ActionEvent event = new ActionEvent( this,
                                                       ActionEvent.ACTION_PERFORMED,
                                                       super.getActionCommand(),
                                                       modifiers );
            firing_repeat = true;
            try {
                super.fireActionPerformed( event );
            }
            finally {
                firing_repeat = false;
            }
        }
    }

    /** Whether the action being performed right now is this button's own repeat (it is held down). */
    final public boolean isFiringRepeat() {
        return firing_repeat;
    }

    /**
     * Whether a mouse event that came through the event queue -- the user's press or release -- is being handed to this
     * button right now: the action a click performs is performed inside its release. (Asking the event queue for "the
     * current event" is not enough: a click that takes the keyboard focus from elsewhere has the focus change
     * dispatched inside it, and that is the current event by the time the action runs.)
     */
    final public boolean isHandlingMouse() {
        return handling_mouse;
    }

    @Override
    final protected void processMouseEvent( final MouseEvent e ) {
        final boolean before = handling_mouse;
        handling_mouse = true;
        try {
            super.processMouseEvent( e );
        }
        finally {
            handling_mouse = before;
        }
    }

    /**
     * Whether the mouse is held down on this button right now. (Not the button model's "pressed": a button that
     * loses the keyboard focus while held -- its action gives the focus to the tree -- is un-pressed by the look and
     * feel, which also performs its action once more, while the mouse is still down and the repeats go on.)
     */
    final public boolean isHeldDown() {
        return pressed && timer.isRunning();
    }

    /** The time between two repeats of a held button, in ms. */
    final public int getRepeatDelay() {
        return delay;
    }

    final private void init() {
        addMouseListener( this );
        timer = new Timer( delay, this );
        timer.setRepeats( true );
    }

    final public boolean isRepeatEnabled() {
        return repeat_enabled;
    }

    @Override
    final public void mouseClicked( final MouseEvent me ) {
        if ( me.getSource() == this ) {
            pressed = false;
            if ( timer.isRunning() ) {
                timer.stop();
            }
        }
    }

    @Override
    final public void mouseEntered( final MouseEvent e ) {
        if ( ( e.getSource() == this ) && isEnabled() && isRepeatEnabled() ) {
            if ( pressed && !timer.isRunning() ) {
                modifiers = e.getModifiersEx();
                timer.setInitialDelay( delay );
                timer.start();
            }
        }
    }

    @Override
    final public void mouseExited( final MouseEvent e ) {
        if ( e.getSource() == this ) {
            if ( timer.isRunning() ) {
                timer.stop();
            }
        }
    }

    @Override
    final public void mousePressed( final MouseEvent e ) {
        if ( ( e.getSource() == this ) && isEnabled() && isRepeatEnabled() ) {
            pressed = true;
            if ( !timer.isRunning() ) {
                modifiers = e.getModifiersEx();
                timer.setInitialDelay( initial_delay );
                timer.start();
            }
        }
    }

    @Override
    final public void mouseReleased( final MouseEvent e ) {
        if ( e.getSource() == this ) {
            pressed = false;
            if ( timer.isRunning() ) {
                timer.stop();
            }
        }
    }

    @Override
    final public void setEnabled( final boolean e ) {
        if ( e != super.isEnabled() ) {
            pressed = false;
            if ( timer.isRunning() ) {
                timer.stop();
            }
        }
        super.setEnabled( e );
    }

    final public void setInitialDelay( final int d ) {
        initial_delay = d;
    }

}