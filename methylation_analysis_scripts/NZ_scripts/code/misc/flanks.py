from collections import Counter
import csv
import glob
import os.path
import pandas as pd

def count_ft_substrings(strings, delimiter):
    substring_counter = Counter()

    for s in strings:
        # Find the position of the delimiter
        end_pos = s.find(delimiter)
        if end_pos != -1:  # Ensure the delimiter exists in the string
            # Extract substring from the start up to the delimiter
            substring = s[:end_pos]
            substring_counter[substring] += 1

    # Find the most common substring
    most_common = substring_counter.most_common(1)
    return most_common[0] if most_common else None


def count_bk_substrings(strings, delimiter):
    substring_counter = Counter()

    for s in strings:
        # Find the position of the delimiter
        start_pos = s.rfind(delimiter)
        if start_pos != -1:  # Ensure the delimiter exists in the string
            # Extract substring starting after the delimiter
            substring = s[start_pos + len(delimiter):]
            substring_counter[substring] += 1

    # Find the most common substring
    most_common = substring_counter.most_common(1)
    return most_common[0] if most_common else None

seqs = []
flanks = []
filepaths = glob.glob("/home/nchai/NiuzhengChai/pure-target/data/interruption_check/pb_dec/seqs_no_cag/*.csv")

for filepath in filepaths:

    with open(filepath, "r") as csv_path:
        csvfile = csv.reader(csv_path, delimiter=',')
        for row in csvfile:
            seqs.append(row[1])

    delimiter = "x"
    
    print("\n", os.path.basename(filepath))

    front = count_ft_substrings(seqs, delimiter)
    print(f"Most common front flank: {front[0]}, Count: {front[1]}")

    back = count_bk_substrings(seqs, delimiter)
    print(f"Most common back flank: {back[0]}, Count: {back[1]}")

    flanks.append([os.path.basename(filepath), front[0], back[0]])

    seqs = []
    
output_df = pd.DataFrame(flanks, columns = ["file", "front_flank", "back_flank"])
output_df.to_csv("/home/nchai/NiuzhengChai/pure-target/data/interruption_check/pb_dec/phased_flanks.csv", index=False)