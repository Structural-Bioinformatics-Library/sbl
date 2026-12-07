package provide sbl_pluginname 1.0

namespace eval ::sbl_pluginname {
    variable plugin_dir [file normalize [file dirname [info script]]]
}

proc sbl_pluginname {} {
    set plugin_dir $::sbl_pluginname::plugin_dir
    set gui_py [file join $plugin_dir gui.py]

    if {![file exists $gui_py]} {
        puts "Error: GUI script not found at $gui_py"
        return
    }

    if {[catch {exec python3 $gui_py &} err]} {
        if {[catch {exec $gui_py &} err2]} {
            puts "Error launching GUI: $err; $err2"
        }
    }
}
