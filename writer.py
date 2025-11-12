import os
import csv

def write_vectors(root, file_name, **kwargs):
    """
    Writes multiple vectors (as columns) to a .dat file.
    Each keyword argument becomes a column.
    """
    file_path = os.path.join(root, f"{file_name}.dat")
    vectors = list(kwargs.values())
    length = len(vectors[0])
    if not all(len(vec) == length for vec in vectors):
        raise ValueError("All vectors must have the same length.")
    rows = zip(*vectors)
    with open(file_path, 'w') as file:
        writer = csv.writer(file, delimiter='\t')
        for row in rows:
            writer.writerow(row)
