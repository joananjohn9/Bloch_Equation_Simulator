import re 


def extract_field_value(folder_name, field_type):
    try:
        pattern = fr"{field_type}[_]field[_]([\d\.]+)"
        match = re.search(pattern, folder_name, re.IGNORECASE)
        return float(match.group(1)) if match else None
    except Exception as e:
        print(f"Error extracting {field_type} field from {folder_name}: {str(e)}")
        return None
