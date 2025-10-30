#!/usr/bin/env python3
# -*- coding: utf-8 -*-
#
# This script works only with the prmtop format introduced in Amber7
#

import sys

# DEFAULT VALUES
get_heavy = False        # get only those torsions involving heavy atoms
get_sidechain = False    # get only those torsions that are not backbone
get_backbone = False     # get only phi, psi and omega angles
select = False           # Select only the angles of a given set of residues

# READING OPTIONS
argv = sys.argv
c = 0  # counter

if len(argv) == 1:
    print('Usage: get_tor.py [OPTIONS] amber_topology.top')
    print('for more info use the option -help')
    sys.exit()

for i in range(1, len(argv)):
    if argv[i] == '-help':
        print('\nUsage of get_tor.py:')
        print('\nSINOPSIS:')
        print('  get_tor.py [OPTIONS] amber_topology.top [> input_of_ptraj]')
        print('\nOPTIONS:')
        print('  -h        Select only torsion angles involving only heavy atoms')
        print('             (i.e., not only Hydrogen)')
        print('\n  -b        Select only torsion angles defining the backbone')
        print('             conformation of polipeptide molecules')
        print('             (Note that -h -b is partially redundant)')
        print('\n  -s        Opposite to -b, select only the torsions that are not involved')
        print('             in backbone conformation (i.e., side-chain torsions)')
        print('             (Note that -b and -s are incompatible options)')
        print('\n  -sel      SELECTION')
        print('             Select only torsions involving a given set of residues, for example:')
        print('             -sel 5-20        selects torsions in residues from 5 to 20')
        print('             -sel 1,5-20,33   as above, but including two more residues: 1 and 33')
        print('\n  -help     Print this quick help.')
        print('\nEXAMPLES:')
        print('  >> get_tor.py peptide6.top > input_torsions.ptraj')
        print('  >> get_tor.py -h -s -sel 3,4,7-10  peptide4.top > input.ptraj')
        sys.exit()
    if argv[i] == '-sel':
        Selection_arg = argv[i + 1]
        select = True
        c += 2
    if argv[i] == '-b':
        get_backbone = True
        c += 1
    if argv[i] == '-s':
        get_sidechain = True
        c += 1
    if argv[i] == '-h':
        get_heavy = True
        c += 1
    if i == (len(argv) - 1):
        topology = open(argv[i], "r")
        c += 1

# CHECKING OPTIONS
if (len(argv) - 1) != c:
    print('\nERROR1: Check the options')
    sys.exit()
if get_backbone and get_sidechain:
    print('\nERROR2: Incompatible options (-s) and (-b)')
    print('If you want to select both sidechain and backbone, do not specify anything')
    sys.exit()

print('trajin PUT-YOUR-TRAYECTORY-HERE')

# MAKING THE LIST OF SELECTED RESIDUES
temp_list1 = []
temp_list2 = []
SelectedResidues = []
if select:
    temp_list1 = Selection_arg.split(',')
    for item in temp_list1:
        temp_list2 = item.split('-')
        if len(temp_list2) > 2:
            print("Bad Argument", temp_list2)
            sys.exit()
        elif len(temp_list2) == 2:
            for j in range(int(temp_list2[0]), int(temp_list2[1]) + 1):
                SelectedResidues.append(j)
        else:
            SelectedResidues.append(int(item))

# READING THE TOPOLOGY
begin_dih_noH = False
begin_dih_withH = False
begin_atom_name = False
begin_residue_p = False
atom_name = []
res_pointer = []
lst = []

# Reading atom names
for line in topology:
    temp_list = line.split()
    if 'ATOM_NAME' in line:
        begin_atom_name = True
    if begin_atom_name and not line.startswith('%'):
        for t in temp_list:
            while len(t) > 4:
                atom_name.append(t[0:4])
                t = t[4:]
            atom_name.append(t)
    if 'FLAG CHARGE' in line:
        break

# Reading residue pointers
for line in topology:
    temp_list = line.split()
    if 'RESIDUE_POINTER' in line:
        begin_residue_p = True
    if begin_residue_p and not line.startswith('%'):
        for t in temp_list:
            res_pointer.append(int(t))
    if 'BOND_FORCE_CONSTANT' in line:
        res_pointer.append(len(atom_name) + 1)
        break

# Reading torsions without hydrogen
for line in topology:
    if 'DIHEDRALS_WITHOUT_HYDROGEN' in line:
        begin_dih_noH = True
    if begin_dih_noH and not line.startswith('%'):
        parts = line.split()
        if len(parts) == 10 and int(parts[3]) >= 0:
            lst.append(parts[0:4])
        if len(parts) == 10 and int(parts[8]) >= 0:
            lst.append(parts[5:9])
        if len(parts) == 5 and int(parts[3]) >= 0:
            lst.append(parts[0:4])
    if 'EXCLUDED_ATOMS_LIST' in line:
        break

# Reading torsions including hydrogen
topology.seek(0)
if not get_heavy:
    for line in topology:
        if 'DIHEDRALS_INC_HYDROGEN' in line:
            begin_dih_withH = True
        if begin_dih_withH and not line.startswith('%'):
            parts = line.split()
            if len(parts) == 10 and int(parts[3]) >= 0:
                lst.append(parts[0:4])
            if len(parts) == 10 and int(parts[8]) >= 0:
                lst.append(parts[5:9])
            if len(parts) == 5 and int(parts[3]) >= 0:
                lst.append(parts[0:4])
        if 'DIHEDRALS_WITHOUT_HYDROGEN' in line:
            break

topology.close()

# GETTING RESNUMER[ATOMNUMBER]
ResNum = []
for i in range(len(res_pointer) - 1):
    for j in range(res_pointer[i], res_pointer[i + 1]):
        ResNum.append(i + 1)

SelectedAtoms = []
for i in SelectedResidues:
    for j in range(len(atom_name)):
        if ResNum[j] == i:
            SelectedAtoms.append(j + 1)  # Making the list of selected atoms

# MAKING THE FIRST LIST  OF TORSIONS
for i in range(len(lst)):
    lst[i][0] = abs(int(lst[i][0])) // 3 + 1
    lst[i][1] = abs(int(lst[i][1])) // 3 + 1
    lst[i][2] = abs(int(lst[i][2])) // 3 + 1
    lst[i][3] = abs(int(lst[i][3])) // 3 + 1

# OBTAINING A NEW LIST WITHOUT REDUNDANCY
new_list = []
for item in lst:
    belong = False
    belongs2back = False
    if (atom_name[item[1] - 1] == 'C' and atom_name[item[2] - 1] == 'N') or \
       (atom_name[item[2] - 1] == 'C' and atom_name[item[1] - 1] == 'N') or \
       (atom_name[item[1] - 1] == 'N' and atom_name[item[2] - 1] == 'CA') or \
       (atom_name[item[2] - 1] == 'N' and atom_name[item[1] - 1] == 'CA') or \
       (atom_name[item[1] - 1] == 'C' and atom_name[item[2] - 1] == 'CA') or \
       (atom_name[item[2] - 1] == 'C' and atom_name[item[1] - 1] == 'CA'):
        belongs2back = True

    for j in new_list:
        if (item[1] == j[1] and item[2] == j[2]) or (item[1] == j[2] and item[2] == j[1]):
            belong = True
            break

    if not belong:
        if get_backbone and belongs2back:
            new_list.append(item)
        elif get_sidechain and not belongs2back:
            new_list.append(item)
        elif not get_backbone and not get_sidechain:
            new_list.append(item)

# PICKING UP THE SELECTED ATOMS WITH THE OPTION "-sel"
if select:
    new_list2 = []
    for item in new_list:
        belongs1 = item[1] in SelectedAtoms
        belongs2 = item[2] in SelectedAtoms
        if belongs1 and belongs2:
            new_list2.append(item)
    new_list = new_list2

# PRINTING OUT
for i, item in enumerate(new_list):
    item = ['@' + str(x) for x in item]
    idx = i + 1
    if idx < 10:
        name = f'd000{idx}.dat'
    elif idx < 100:
        name = f'd00{idx}.dat'
    elif idx < 1000:
        name = f'd0{idx}.dat'
    else:
        name = f'd{idx}.dat'
    print(f'dihedral {name[:5]} {item[0]} {item[1]} {item[2]} {item[3]} out {name}')

with open("atoms_in_tor.info", "w") as info:
    for item in new_list:
        info.write(f"{str(item[1])[1:]}  {str(item[2])[1:]}\n")

print('matrix dist :*@* :*@* out distance_matrix.dat')
