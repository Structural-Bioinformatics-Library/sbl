# this post-link goes against conda recommandations since it supposes pymol-open-source is installed
# it also supposes that lightingsettings_gui plugin is present (it's a default atm of writting)
find ${PREFIX} -d -name lightingsettings_gui | xargs -I {} cp ${PREFIX}/plugins/pymol/* {}/../
