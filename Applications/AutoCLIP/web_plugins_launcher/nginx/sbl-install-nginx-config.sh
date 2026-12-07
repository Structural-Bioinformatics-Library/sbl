#!/usr/bin/env bash
# sbl-install-nginx-config.sh
#
# Copy the SBL plugins Nginx config files into place and enable the site.
# Run as root (or with sudo).
#
# Usage:
#   sudo bash sbl-install-nginx-config.sh
#
set -euo pipefail

SCRIPT_DIR="$(cd "$(dirname "$0")" && pwd)"

echo "==> Installing Nginx site config..."
cp "$SCRIPT_DIR/sbl-plugins.conf" /etc/nginx/sites-available/sbl-plugins.conf

echo "==> Installing initial plugin map..."
cp "$SCRIPT_DIR/sbl_plugins_map.conf" /etc/nginx/sbl_plugins_map.conf

echo "==> Creating session static-files directory..."
mkdir -p /var/lib/sblwebplugins/ngl

echo "==> Enabling site..."
ln -sf /etc/nginx/sites-available/sbl-plugins.conf /etc/nginx/sites-enabled/

echo "==> Testing Nginx configuration..."
nginx -t

echo "==> Reloading Nginx..."
systemctl reload nginx

echo "Done.  The SBL plugins site is now active."
echo ""
echo "Notes:"
echo "  - Edit /etc/nginx/sites-available/sbl-plugins.conf to add your TLS certs."
echo "  - The launcher will auto-update /etc/nginx/sbl_plugins_map.conf as plugins start/stop."
echo "  - Set SBL_NGINX_MAP_PATH if you want the map file elsewhere."
echo "  - Set SBL_NGINX_RELOAD_CMD='' to disable auto-reload during development."
