# utils.py
from unit_registry import Q_ as Quantity
from tabulate import tabulate

def print_table(name_table, headers1, data):
    print(f"\nTable: {name_table}\n")
    formatted_data = []
    for row in data:
        formatted_row = []
        for item in row:
            if isinstance(item, Quantity):
                formatted_row.append(f"{item.magnitude:.3f} {item.units:~P}")  # Changed .4g to .3f
            else:
                formatted_row.append(item)
        formatted_data.append(formatted_row)
    print(tabulate(formatted_data, headers=headers1, tablefmt="pretty", numalign="left", stralign="left"))

def calc_error(py, asp):
    if (isinstance(py, Quantity) and py.magnitude == 0) or (isinstance(py, (int, float)) and py == 0) or asp == 0:
        return float('inf')  # Or some other appropriate error value
    elif isinstance(py, Quantity) and py.magnitude != 0 and isinstance(asp, (int, float)):
        return abs(py.magnitude - asp) / abs(py.magnitude) * 100
    elif isinstance(py, (int, float)) and py != 0 and isinstance(asp, (int, float)):
        return abs(py - asp) / abs(py) * 100
    return float('inf')

def add_aspen_y_error(data_py, aspen_msw2, aspen_msw3):
    table_ext = []
    for i, row in enumerate(data_py):
        msw2_py = row[2]
        msw3_py = row[3]
        msw2_asp = aspen_msw2[i] if i < len(aspen_msw2) else ""
        msw3_asp = aspen_msw3[i] if i < len(aspen_msw3) else ""

        error_msw2 = calc_error(msw2_py, msw2_asp)
        error_msw3 = calc_error(msw3_py, msw3_asp)

        table_ext.append([
            row[0], row[1], msw2_py, msw2_asp, error_msw2, msw3_py, msw3_asp, error_msw3
        ])
    return table_ext
    

