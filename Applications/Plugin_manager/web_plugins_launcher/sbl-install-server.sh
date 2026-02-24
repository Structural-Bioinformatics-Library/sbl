#!/usr/bin/env bash
# sbl-install-server.sh — one-shot setup for the SBL web-plugins server.
#
# Run as root (or with sudo) on the target VM.
#
# Tailored to the existing sbl.inria.fr server:
#   - User: sbl  (already exists, home /srv/sbl)
#   - Python: /srv/sbl/miniforge3/envs/sbl/bin/
#   - Nginx: RHEL-style (conf.d/, proxy.d/) — NO sites-available
#   - TLS: managed externally at /etc/dsissl/auto/sbl.inria.fr/
#
# What it does:
#   1. Creates runtime directories with correct ownership
#   2. Installs the sudoers rule (nginx reload without password)
#   3. Installs Nginx plugin map (http level) + location snippet (server level)
#   4. Installs the systemd service unit
#   5. Enables and starts the launcher service
#
# Usage:
#   # generate the web plugins using plugin manager; pixi run install to get the sblwebplugins/ directory
#   # copy the sblwebplugins/ directory to the target server, then run this script from within that directory:
#   sudo bash sbl-install-server.sh
#
set -euo pipefail

SCRIPT_DIR="$(cd "$(dirname "$0")" && pwd)"
SVC_USER="sbl"
SVC_HOME="/srv/sbl"

# ── helpers ─────────────────────────────────────────────────────────────
info()  { echo "==> $*"; }
warn()  { echo "WARNING: $*" >&2; }

# ── 1. Runtime directories ─────────────────────────────────────────────
info "Creating runtime directories ..."
mkdir -p /var/lib/sblwebplugins/ngl
mkdir -p /var/lib/sblwebplugins/sessions
chown -R "$SVC_USER":"$SVC_USER" /var/lib/sblwebplugins

# ── 2. Sudoers rule (nginx reload) ─────────────────────────────────────
SUDOERS_FILE="/etc/sudoers.d/sbl-nginx"
info "Installing sudoers rule → $SUDOERS_FILE"
cat > "$SUDOERS_FILE" <<EOF
# Allow the $SVC_USER service user to reload nginx without a password.
$SVC_USER ALL=NOPASSWD: /bin/systemctl reload nginx
EOF
chmod 0440 "$SUDOERS_FILE"
# Validate syntax
if ! visudo -cf "$SUDOERS_FILE" &>/dev/null; then
    warn "Sudoers file failed syntax check — removing."
    rm -f "$SUDOERS_FILE"
fi

# ── 3. Nginx map file (http level → conf.d/) ──────────────────────────
NGINX_MAP="/etc/nginx/conf.d/sbl_plugins_map.conf"
info "Preparing Nginx plugin map → $NGINX_MAP"
if [ -f "$SCRIPT_DIR/nginx/sbl_plugins_map.conf" ]; then
    cp "$SCRIPT_DIR/nginx/sbl_plugins_map.conf" "$NGINX_MAP"
else
    # Minimal empty map so nginx -t won't fail on missing $panel_upstream
    cat > "$NGINX_MAP" <<'MAPEOF'
map $plugin $panel_upstream {
    default 127.0.0.1:1;
}
MAPEOF
fi
chown "$SVC_USER":"$SVC_USER" "$NGINX_MAP"
chmod 0644 "$NGINX_MAP"

# ── 4. Nginx location snippet (server level → proxy.d/) ───────────────
mkdir -p /etc/nginx/proxy.d
if [ -f "$SCRIPT_DIR/nginx/sbl-plugins.conf" ]; then
    info "Installing Nginx proxy locations → /etc/nginx/proxy.d/sbl-plugins.conf"
    cp "$SCRIPT_DIR/nginx/sbl-plugins.conf" /etc/nginx/proxy.d/sbl-plugins.conf
    info "Testing Nginx configuration ..."
    nginx -t
    info "Reloading Nginx ..."
    systemctl reload nginx
else
    warn "nginx/sbl-plugins.conf not found — skipping Nginx location setup."
fi

# ── 5. Systemd service units ───────────────────────────────────────────
UNIT_SRC="$SCRIPT_DIR/systemd/sbl-web-plugins-launcher.service"
UNIT_DST="/etc/systemd/system/sbl-web-plugins-launcher.service"

if [ -f "$UNIT_SRC" ]; then
    info "Installing systemd unit → $UNIT_DST"
    cp "$UNIT_SRC" "$UNIT_DST"
else
    warn "systemd/sbl-web-plugins-launcher.service not found — skipping."
fi

# ── 6. Nginx map-reload path unit (watches map file, reloads nginx) ────
PATH_SRC="$SCRIPT_DIR/systemd/sbl-nginx-map-reload.path"
PATH_SVC_SRC="$SCRIPT_DIR/systemd/sbl-nginx-map-reload.service"
if [ -f "$PATH_SRC" ] && [ -f "$PATH_SVC_SRC" ]; then
    info "Installing nginx map-reload path unit ..."
    cp "$PATH_SRC"     /etc/systemd/system/sbl-nginx-map-reload.path
    cp "$PATH_SVC_SRC" /etc/systemd/system/sbl-nginx-map-reload.service
else
    warn "systemd/sbl-nginx-map-reload.{path,service} not found — skipping."
fi

# Reload systemd and enable all units
systemctl daemon-reload
if [ -f "$UNIT_DST" ]; then
    systemctl enable sbl-web-plugins-launcher
fi
if [ -f /etc/systemd/system/sbl-nginx-map-reload.path ]; then
    systemctl enable --now sbl-nginx-map-reload.path
    info "Nginx map-reload path unit enabled."
fi
if [ -f "$UNIT_DST" ]; then
    info "Starting the launcher service ..."
    systemctl restart sbl-web-plugins-launcher
    systemctl --no-pager status sbl-web-plugins-launcher || true
fi

# ── Done ────────────────────────────────────────────────────────────────
echo ""
info "Setup complete."
echo ""
echo "Verify:"
echo "  curl -s http://127.0.0.1:9000/healthz"
echo "  curl -sk https://sbl.inria.fr/plugins/"
echo "  journalctl -u sbl-web-plugins-launcher -n 80 --no-pager"
echo ""
echo "Environment overrides (systemctl edit sbl-web-plugins-launcher):"
echo "  SBL_PUBLIC_HOST         hostname for WebSocket origin (default: sbl.inria.fr)"
echo "  SBL_DEV_MODE=1          enable --dev on panel serve"
echo "  SBL_NGINX_RELOAD_CMD='' disable auto nginx reload (handled by path unit)"
echo ""
echo "Nginx map-reload:"
echo "  The sbl-nginx-map-reload.path unit watches the map file and"
echo "  reloads nginx automatically when it changes. Check status:"
echo "  systemctl status sbl-nginx-map-reload.path"
