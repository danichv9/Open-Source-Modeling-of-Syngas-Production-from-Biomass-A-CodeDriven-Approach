# utils2.py
from imports import tabulate
from unit_registry2 import ureg, Q_

def format_table_row(name, unit_str, calculated):
    """Formats a row for the table"""
    calculated_value = calculated.magnitude if isinstance(calculated, Q_) else calculated
       
    return [name, unit_str, f"{calculated_value:.4g}"]

def print_comparison_table(title, data):
    """Prints a formatted table comparing calculated values with Aspen references."""
    headers = ["Parameter", "Units", "PYTHON"]
    print(f"\n--- {title} ---\n")
    print(tabulate(data, headers=headers, tablefmt="pretty"))
    

#def format_table_row(name, unit_str, calculated, aspen_ref):
#    """Formats a row for the comparison table with error calculation, handling pint quantities."""
#    calculated_value = calculated.magnitude if isinstance(calculated, Q_) else calculated
#    aspen_ref_value = aspen_ref.magnitude if isinstance(aspen_ref, Q_) else aspen_ref

#    error = abs(calculated_value - aspen_ref_value) / abs(calculated_value) * 100 if calculated_value != 0 else 0
#    return [name, unit_str, f"{calculated_value:.4g}", f"{aspen_ref_value:.4g}", f"{error:.2f}"]

#def print_comparison_table(title, data):
#    """Prints a formatted table comparing calculated values with Aspen references."""
#    headers = ["Parameter", "Units", "PYTHON", "ASPEN", "Error (%)"]
#    print(f"\n--- {title} ---\n")
#    print(tabulate(data, headers=headers, tablefmt="pretty"))
    