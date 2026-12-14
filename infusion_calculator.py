################### this is a calculator I built to calculate volumes to put into my In-Fusion cloning reactions so I don't have to do it manually every time or figure it out for multiple molar ratios. You input the folowing:
### vector length (bp)
### insert length (bp)
### desired vector mass (e.g. 50ng)
### vector concentration (ng/uL)
### insert concentration (ng/uL)
### desired total reaction volume (e.g. 10uL)
###############
############### the calculator will output a table of all volumes of each in-fusion reaction component, bringing the volume to the total desired volume with water. It will list the following:
### vector volume
### insert volume
### in-fusion premix (master mix)
### H2O (bring to total volume)
############### it reports this for multiple molar ratios, although 2:1 is generally the agreed ratio to use. It also outputs positive and negative controls based on the reagents included in the kit.

#!/usr/bin/env python3
import sys

def calculate_ligation_parameters(vector_length, insert_length, desired_vector_mass, vector_concentration, insert_concentration, desired_reaction_volume):
    ratios = [1, 2, 3, 5, 7]
    insert_masses = [desired_vector_mass * ratio * insert_length / vector_length for ratio in ratios]
    vector_volume = desired_vector_mass / vector_concentration
    insert_volumes = [insert_mass / insert_concentration for insert_mass in insert_masses]
    infusion_premix_volume = 1.0 * desired_reaction_volume / 5.0
    dH2O_volume = [desired_reaction_volume - (vector_volume + infusion_premix_volume + insert_volume) for insert_volume in insert_volumes]

    return ratios, insert_masses, vector_volume, insert_volumes, infusion_premix_volume, dH2O_volume

def calculate_controls(vector_volume, control_total_volume=5.0):
    pos = {
        "Vector vol. (uL)": 0.5,
        "Insert vol. (uL)": 1.0,
        "In-Fusion Premix (uL)": 1.0,
    }
    pos["dH2O vol. (uL)"] = control_total_volume - sum(pos.values())

    neg1 = {
        "Vector vol. (uL)": 0.5,
        "Insert vol. (uL)": 0.0,
        "In-Fusion Premix (uL)": 1.0,
    }
    neg1["dH2O vol. (uL)"] = control_total_volume - sum(neg1.values())

    neg2 = {
        "Vector vol. (uL)": vector_volume,
        "Insert vol. (uL)": 0.0,
        "In-Fusion Premix (uL)": 1.0,
    }
    neg2["dH2O vol. (uL)"] = control_total_volume - sum(neg2.values())

    return pos, neg1, neg2

def main():
    if len(sys.argv) != 7:
        print("\nUsage: python infusion_calculator.py <vector_length>(bp) <insert_length>(bp) <desired_vector_mass>(ng) <vector_concentration>(ng/uL) <insert_concentration>(ng/uL) <desired_reaction_volume>(uL)\n")
        print("Example: python infusion_calculator.py 6000 500 100 15.2 12.0 10\n")
        sys.exit(1)

    vector_length = int(sys.argv[1])
    insert_length = int(sys.argv[2])
    desired_vector_mass = float(sys.argv[3])
    vector_concentration = float(sys.argv[4])
    insert_concentration = float(sys.argv[5])
    desired_reaction_volume = float(sys.argv[6])

    ratios, insert_masses, vector_volume, insert_volumes, infusion_premix_volume, dH2O_volume = calculate_ligation_parameters(
        vector_length, insert_length, desired_vector_mass, vector_concentration, insert_concentration, desired_reaction_volume
    )

    # get control rxns
    pos, neg1, neg2 = calculate_controls(vector_volume, control_total_volume=5.0)

    # build headers
    ctrl_labels = ["Pos", "Neg op1", "Neg op2"]
    ratio_labels = [f"{r}:1" for r in ratios]
    all_labels = ctrl_labels + ratio_labels

    # build rows
    rows = [
        ("Required insert mass (ng)", [None, None, None] + insert_masses),
        ("Vector vol. (uL)", [pos["Vector vol. (uL)"], neg1["Vector vol. (uL)"], neg2["Vector vol. (uL)"]] + [vector_volume] * len(ratios)),
        ("Insert vol. (uL)", [pos["Insert vol. (uL)"], neg1["Insert vol. (uL)"], neg2["Insert vol. (uL)"]] + insert_volumes),
        ("In-Fusion Premix (uL)", [pos["In-Fusion Premix (uL)"], neg1["In-Fusion Premix (uL)"], neg2["In-Fusion Premix (uL)"]] + [infusion_premix_volume] * len(ratios)),
        ("dH2O vol. (uL)", [pos["dH2O vol. (uL)"], neg1["dH2O vol. (uL)"], neg2["dH2O vol. (uL)"]] + dH2O_volume),
    ]

    # Print table
    print("\nIn-Fusion Cloning Reaction Volumes\n")
    header = "{:<30}".format("") + "".join(f"{label:>14}" for label in all_labels)
    print(header)
    print("-" * len(header))
    for label, values in rows:
        line = "{:<30}".format(label)
        for val in values:
            if val is None:  # "Required insert mass" not defined for controls
                line += f"{'--':>14}"
            else:
                line += f"{val:>14.2f}"
        print(line)

if __name__ == "__main__":
    main()
