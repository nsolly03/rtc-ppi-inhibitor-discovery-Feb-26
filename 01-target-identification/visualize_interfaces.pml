# PyMOL script for RTC interface visualization
set cartoon_fancy_helices, 1
set cartoon_fancy_sheets, 1
set_color chain_a, [0.2, 0.4, 0.8]
set_color chain_b, [0.9, 0.3, 0.2]
set_color interface, [1.0, 0.8, 0.0]


# NSP8_NSP7
load ../results/structures/alphafold3/NSP8_NSP7/NSP8_NSP7_best_model.cif, NSP8_NSP7
select NSP8_NSP7_A, NSP8_NSP7 and chain A
select NSP8_NSP7_B, NSP8_NSP7 and chain B
color chain_a, NSP8_NSP7_A
color chain_b, NSP8_NSP7_B
as cartoon, NSP8_NSP7
select NSP8_NSP7_interface, byres ( (NSP8_NSP7_A within 8 of NSP8_NSP7_B) or (NSP8_NSP7_B within 8 of NSP8_NSP7_A) )
show sticks, NSP8_NSP7_interface
color interface, NSP8_NSP7_interface
label NSP8_NSP7_interface and name CA, "%s-%s" % (resn, resi)
print "Loaded NSP8_NSP7: NSP8 (blue) - NSP7 (red), Interface (yellow)"
save NSP8_NSP7_view.pse, NSP8_NSP7


# NSP10_NSP14
load ../results/structures/alphafold3/NSP10_NSP14/NSP10_NSP14_best_model.cif, NSP10_NSP14
select NSP10_NSP14_A, NSP10_NSP14 and chain A
select NSP10_NSP14_B, NSP10_NSP14 and chain B
color chain_a, NSP10_NSP14_A
color chain_b, NSP10_NSP14_B
as cartoon, NSP10_NSP14
select NSP10_NSP14_interface, byres ( (NSP10_NSP14_A within 8 of NSP10_NSP14_B) or (NSP10_NSP14_B within 8 of NSP10_NSP14_A) )
show sticks, NSP10_NSP14_interface
color interface, NSP10_NSP14_interface
label NSP10_NSP14_interface and name CA, "%s-%s" % (resn, resi)
print "Loaded NSP10_NSP14: NSP10 (blue) - NSP14 (red), Interface (yellow)"
save NSP10_NSP14_view.pse, NSP10_NSP14


# NSP12_NSP7
load ../results/structures/alphafold3/NSP12_NSP7/NSP12_NSP7_best_model.cif, NSP12_NSP7
select NSP12_NSP7_A, NSP12_NSP7 and chain A
select NSP12_NSP7_B, NSP12_NSP7 and chain B
color chain_a, NSP12_NSP7_A
color chain_b, NSP12_NSP7_B
as cartoon, NSP12_NSP7
select NSP12_NSP7_interface, byres ( (NSP12_NSP7_A within 8 of NSP12_NSP7_B) or (NSP12_NSP7_B within 8 of NSP12_NSP7_A) )
show sticks, NSP12_NSP7_interface
color interface, NSP12_NSP7_interface
label NSP12_NSP7_interface and name CA, "%s-%s" % (resn, resi)
print "Loaded NSP12_NSP7: NSP12 (blue) - NSP7 (red), Interface (yellow)"
save NSP12_NSP7_view.pse, NSP12_NSP7


# NSP12_NSP9
load ../results/structures/alphafold3/NSP12_NSP9/NSP12_NSP9_best_model.cif, NSP12_NSP9
select NSP12_NSP9_A, NSP12_NSP9 and chain A
select NSP12_NSP9_B, NSP12_NSP9 and chain B
color chain_a, NSP12_NSP9_A
color chain_b, NSP12_NSP9_B
as cartoon, NSP12_NSP9
select NSP12_NSP9_interface, byres ( (NSP12_NSP9_A within 8 of NSP12_NSP9_B) or (NSP12_NSP9_B within 8 of NSP12_NSP9_A) )
show sticks, NSP12_NSP9_interface
color interface, NSP12_NSP9_interface
label NSP12_NSP9_interface and name CA, "%s-%s" % (resn, resi)
print "Loaded NSP12_NSP9: NSP12 (blue) - NSP9 (red), Interface (yellow)"
save NSP12_NSP9_view.pse, NSP12_NSP9


# NSP12_NSP13
load ../results/structures/alphafold3/NSP12_NSP13/NSP12_NSP13_best_model.cif, NSP12_NSP13
select NSP12_NSP13_A, NSP12_NSP13 and chain A
select NSP12_NSP13_B, NSP12_NSP13 and chain B
color chain_a, NSP12_NSP13_A
color chain_b, NSP12_NSP13_B
as cartoon, NSP12_NSP13
select NSP12_NSP13_interface, byres ( (NSP12_NSP13_A within 8 of NSP12_NSP13_B) or (NSP12_NSP13_B within 8 of NSP12_NSP13_A) )
show sticks, NSP12_NSP13_interface
color interface, NSP12_NSP13_interface
label NSP12_NSP13_interface and name CA, "%s-%s" % (resn, resi)
print "Loaded NSP12_NSP13: NSP12 (blue) - NSP13 (red), Interface (yellow)"
save NSP12_NSP13_view.pse, NSP12_NSP13


set grid_mode, 1
set grid_slot, 1, NSP8_NSP7
set grid_slot, 2, NSP10_NSP14
set grid_slot, 3, NSP12_NSP7
set grid_slot, 4, NSP12_NSP9
set grid_slot, 5, NSP12_NSP13

print "========================================"
print "All 5 RTC interfaces loaded!"
print "Grid mode: ON (view all 5 at once)"
print "========================================"
