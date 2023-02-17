[ -z "$SBL_PATH" ] && echo "SBL_PATH is not set but must be set. It must point to a directory containing the sbl project." && exit
[ -z "$SBL_WEBSITE_RESOURCES_PATH" ] && echo "SBL_WEBSITE_RESOURCES_PATH is not set, and must point to a directory containing the ngl.js file." && exit
[ -z "$SBL_PANEL_PASSWORD" ] && echo "SBL_PANEL_PASSWORD is not set, while it won't stop the app from working, the commands won't be stored in the database."

export PYTHONPATH=$PYTHONPATH:$SBL_PATH/Applications/Interactive_demos/python/SBL/

panel serve --address 0.0.0.0 --port 5005 --allow-websocket-origin=127.0.0.1 --allow-websocket-origin=0.0.0.0:5005 --allow-websocket-origin=localhost \
$SBL_PATH/Applications/Space_filling_model_interface/demos/Space_filling_model_interface/Space_filling_model_interface-panel.py \
$SBL_PATH/Applications/Space_filling_model_interface_finder/demos/Space_filling_model_interface_finder/Space_filling_model_interface_finder_chains-panel.py \
$SBL_PATH/Applications/Space_filling_model_interface_finder/demos/Space_filling_model_interface_finder/Space_filling_model_interface_finder_domains-panel.py \
$SBL_PATH/Applications/Space_filling_model_surface_volume/demos/Space_filling_model_surface_volume/Space_filling_model_surface_volume-panel.py \
$SBL_PATH/Applications/Space_filling_model_shelling_diagram_surface_encoding/demos/Space_filling_model_shelling_diagram_surface_encoding/Space_filling_model_shelling_diagram_surface_encoding-panel.py \
--static-dirs assets=./ ext=$SBL_WEBSITE_RESOURCES_PATH --autoreload
