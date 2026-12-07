# Accessing values directly
tmp   = database.get_all_data_values_from_database("restrictions/item/total_volume")
volumes = PALSE_DS_manipulator.convert_listoflists_to_list( tmp )

# Accessing elements, and then values within elements
elements = PALSE_DS_manipulator.convert_listoflists_to_list(database.get_all_elements_from_database("restrictions/item"))
volumes = []
for el in elements:
    volumes.append( PALSE_DS_manipulator.convert_listoflists_to_list(database.get_all_data_values_from_elements([el], "total_volume")) )
