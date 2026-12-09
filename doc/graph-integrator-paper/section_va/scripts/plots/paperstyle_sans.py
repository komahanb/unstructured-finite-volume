"""Sans-serif variant of paperstyle: Fira Sans Medium for text and math, with real designed weights."""
import matplotlib
from matplotlib import font_manager as fm
import paperstyle  # sizes, line widths, ticks
import os
D = os.environ.get('FIRA_SANS', os.path.expanduser('~/.local/share/fonts/firasans')) + '/'
for f in ('FiraSans-Regular.ttf', 'FiraSans-Italic.ttf', 'FiraSans-Medium.ttf', 'FiraSans-MediumItalic.ttf', 'FiraSans-SemiBold.ttf', 'FiraSans-SemiBoldItalic.ttf'):
    fm.fontManager.addfont(D + f)
matplotlib.rcParams.update({
    'font.family': 'sans-serif', 'font.sans-serif': ['Fira Sans', 'DejaVu Sans'], 'font.weight': 400,
    # axis labels heavier and larger than the tick labels, which are regular, smaller and dark gray
    'axes.labelweight': 600, 'axes.labelsize': 12.5, 'axes.titleweight': 600,
    'xtick.labelsize': 10, 'ytick.labelsize': 10, 'xtick.labelcolor': '#333333', 'ytick.labelcolor': '#333333',
    'legend.fontsize': 10.5,
    'mathtext.fontset': 'custom', 'mathtext.rm': 'Fira Sans', 'mathtext.it': 'Fira Sans:italic:semibold',
    'mathtext.bf': 'Fira Sans:semibold', 'mathtext.sf': 'Fira Sans:medium', 'mathtext.cal': 'Fira Sans:medium',
    'mathtext.fallback': 'stixsans',
})
