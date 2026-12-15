"""Material choices for configurable applicators and homogeneous targets."""

# Values are Geant4 NIST names or keys from the lab's PEGS archive.
APPLICATOR_MATERIALS = {
    'reference': ('Reference PMMA', 'PMMA521ICRU'),
    'polycarbonate': ('Polycarbonate', 'G4_POLYCARBONATE'),
    'polyethylene': ('Polyethylene', 'G4_POLYETHYLENE'),
    'peek': ('PEEK (lab H/C/O)', 'TecaPeek_HCO'),
    'aluminum': ('Aluminum', 'G4_Al'),
}

TARGET_MATERIALS = {
    'water': ('Water', 'G4_WATER'),
    'air': ('Air', 'G4_AIR'),
    'rw3': ('RW3 (lab PEGS)', 'RW3'),
    'pmma': ('PMMA (acrylic)', 'G4_PLEXIGLASS'),
    'polystyrene': ('Polystyrene', 'G4_POLYSTYRENE'),
    'tissue-plastic': ('A-150 tissue-equivalent plastic', 'G4_A-150_TISSUE'),
    'compact-bone': ('Compact bone (ICRU)', 'G4_BONE_COMPACT_ICRU'),
    'aluminum': ('Aluminum', 'G4_Al'),
}
