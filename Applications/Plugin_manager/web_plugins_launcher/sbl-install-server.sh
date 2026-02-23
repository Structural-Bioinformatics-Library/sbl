#!/usr/bin/env bash
# sbl-install-server.sh — one-shot setup for the SBL web-plugins server.
#
# Run as root (or with sudo) on the target VM.
#
# What it does:
#   1. Creates the sblweb system user
#   2. Creates runtime directories with correct ownership
#   3. Installs the sudoers rule (nginx reload without password)
#   4. Installs the systemd service unit
#   5. Installs Nginx site config + initial plugin map
#   6. Enables and starts the launcher service
#
# Usage:
#   sudo bash sbl-install-server.sh
#
set -euo pipefail

SCRIPT_DIR="$(cd "$(dirname "$0")" && pwd)"
SVC_USER="sblweb"
SVC_HOME="/opt/sblwebplugins"

# ── helpers ─────────────────────────────────────────────────────────────
info()  { echo "==> $*"; }
warn()  { echo "WARNING: $*" >&2; }

# ── 1. Service user ────────────────────────────────────────────────────
if id "$SVC_USER" &>/dev/null; then
    info "User '$SVC_USER' already exists — skipping creation."
else
    info "Creating system user '$SVC_USER' ..."
    useradd --system --create-home \
        --home-dir "$SVC_HOME" \
        --shell /usr/sbin/nologin \
        "$SVC_USER"
fi

# ── 2. Runtime directories ─────────────────────────────────────────────
info "Creating runtime directories ..."
mkdir -p "$SVC_HOME"
mkdir -p /var/lib/sblwebplugins/ngl
mkdir -p /var/lib/sblwebplugins/sessions
chown -R "$SVC_USER":"$SVC_USER" "$SVC_HOME"
chown -R "$SVC_USER":"$SVC_USER" /var/lib/sblwebplugins

# ── 3. Sudoers rule (nginx reload) ─────────────────────────────────────
SUDOERS_FILE="/etc/sudoers.d/sblweb-nginx"
info "Installing sudoers rule → $SUDOERS_FILE"
cat > "$SUDOERS_FILE" <<'EOF'
# Allow the sblweb service user to reload nginx without a password.
sblweb ALL=NOPASSWD: /bin/systemctl reload nginx
EOF
chmod 0440 "$SUDOERS_FILE"
# Validate syntax
if ! visudo -cf "$SUDOERS_FILE" &>/dev/null; then
    warn "Sudoers file failed syntax check — removing."
    rm -f "$SUDOERS_FILE"
fi

# ── 4. Nginx map file ownership ────────────────────────────────────────
info "Preparing Nginx map file ..."
NGINX_MAP="/etc/nginx/sbl_plugins_map.conf"
if [ -f "$SCRIPT_DIR/nginx/sbl_plugins_map.conf" ]; then
    cp "$SCRIPT_DIR/nginx/sbl_plugins_map.conf" "$NGINX_MAP"
else
    touch "$NGINX_MAP"
fi
chown "$SVC_USER":"$SVC_USER" "$NGINX_MAP"
chmod 0644 "$NGINX_MAP"

# ── 5. Nginx site config ───────────────────────────────────────────────
if [ -f "$SCRIPT_DIR/nginx/sbl-plugins.conf" ]; then
    info "Installing Nginx site config ..."
    cp "$SCRIPT_DIR/nginx/sbl-plugins.conf" /etc/nginx/sites-available/sbl-plugins.conf
    ln -sf /etc/nginx/sites-available/sbl-plugins.conf /etc/nginx/sites-enabled/
    info "Testing Nginx configuration ..."
    nginx -t
    info "Reloading Nginx ..."
    systemctl reload nginx
else
    warn "nginx/sbl-plugins.conf not found — skipping Nginx site setup."
fi

# ── 6. Systemd service unit ────────────────────────────────────────────
UNIT_SRC="$SCRIPT_DIR/systemd/sbl-web-plugins-launcher.service"
UNIT_DST="/etc/systemd/system/sbl-web-plugins-launcher.service"

if [ -f "$UNIT_SRC" ]; then
    info "Installing systemd unit → $UNIT_DST"
    cp "$UNIT_SRC" "$UNIT_DST"
    systemctl daemon-reload
    systemctl enable sbl-web-plugins-launcher
    info "Starting the launcher service ..."
    systemctl start sbl-web-plugins-launcher
    systemctl --no-pager status sbl-web-plugins-launcher || true
else
    warn "systemd/sbl-web-plugins-launcher.service not found — skipping."
fi

# ── Done ────────────────────────────────────────────────────────────────
echo ""
info "Setup complete."
echo ""
echo "Next steps:"
echo "  1. Edit /etc/nginx/sites-available/sbl-plugins.conf to configure TLS certs."
echo "  2. Deploy plugin code to $SVC_HOME/ (gui.py, templates/, static/, etc.)."
echo "  3. Verify: curl -s http://127.0.0.1:9000/healthz"
echo "  4. Logs:  journalctl -u sbl-web-plugins-launcher -f"
echo ""
echo "Environment overrides (set in a drop-in: systemctl edit sbl-web-plugins-launcher):"
echo "  SBL_PUBLIC_HOST         hostname for WebSocket origin (default: sbl.inria.fr)"
echo "  SBL_DEV_MODE=1          enable --dev on panel serve"
echo "  SBL_NGINX_RELOAD_CMD='' disable auto nginx reload (dev)"
