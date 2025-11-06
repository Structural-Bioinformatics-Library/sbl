package provide sbl_pluginname 1.0

proc sbl_pluginname {} {
    set plugin_root [lindex $::auto_path 0]
    set plugin_dir [file join $plugin_root sbl_pluginname]

    exec $plugin_dir/gui.py &
}
