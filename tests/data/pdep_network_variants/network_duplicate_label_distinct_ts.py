# Two path reactions copied from a real explored network: both carry the label 'reaction9', but
# they go through different transition states (TS8 and TS9), so they can be told apart.
#
# RMG writes this label in arkane/pdep.py:665-666 (PressureDependenceJob.save_input_file), which
# assigns 'reaction{i + 1}' only to a reaction whose label is empty. rmgpy/rmg/pdep.py:875-876 calls
# it again at every network update, positions shift between saves, and a reaction labelled at an
# earlier save keeps its label, so a later unlabelled reaction can be given the same one.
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
    transitionState = 'TS9',
    kinetics = Arrhenius(A=(1e+07,'m^3/(mol*s)'), n=0, Ea=(0,'kJ/mol'), T0=(1,'K'), comment="""family: Birad_R_Recombination"""),
)

network(
    label = 'duplicate_label',
    isomers = ['O=[C]O(8)', '[CH]1OO1(4)'],
    reactants = [['[H](6)', '[O][C]=O(7)'], ['[H](6)', '[C]1OO1(12)']],
    bathGas = {},
)
