# Synthetic: the two real 'reaction9' blocks of network_duplicate_label_distinct_ts.py with the
# second block moved onto TS8, so the label and the transition state both collide and nothing
# in the file tells the two reactions apart. No real network seen so far has this shape.
#
# It lives under ``tests/data/pdep_network_variants/`` rather than ``tests/data/pdep_network/``
# because the latter is a ``t3.paths['PDep SA']`` target that other tests ``shutil.rmtree``.

species(
    label = '[H](6)',
)

species(
    label = '[O][C]=O(7)',
)

species(
    label = 'O=[C]O(8)',
)

species(
    label = '[C]1OO1(12)',
)

species(
    label = '[CH]1OO1(4)',
)

transitionState(
    label = 'TS8',
)

transitionState(
    label = 'TS9',
)

reaction(
    label = 'reaction9',
    reactants = ['[H](6)', '[O][C]=O(7)'],
    products = ['O=[C]O(8)'],
    transitionState = 'TS8',
    kinetics = Arrhenius(A=(1.82057e+14,'m^3/(mol*s)'), n=-2.74437, Ea=(0,'kJ/mol'), T0=(1,'K'), comment="""family: R_Recombination"""),
)

reaction(
    label = 'reaction9',
    reactants = ['[H](6)', '[C]1OO1(12)'],
    products = ['[CH]1OO1(4)'],
    transitionState = 'TS8',
    kinetics = Arrhenius(A=(1e+07,'m^3/(mol*s)'), n=0, Ea=(0,'kJ/mol'), T0=(1,'K'), comment="""family: Birad_R_Recombination"""),
)

network(
    label = 'duplicate_label',
    isomers = ['O=[C]O(8)', '[CH]1OO1(4)'],
    reactants = [['[H](6)', '[O][C]=O(7)'], ['[H](6)', '[C]1OO1(12)']],
    bathGas = {},
)
