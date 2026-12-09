"""Shared figure style of the paper: Latin Modern Roman for the values, the legends and the mathematics, and
its demibold cut, larger, for the axis labels and titles, at sizes that stay legible at the column width."""
import matplotlib
from matplotlib import font_manager as fm

LM = '/usr/share/texmf/fonts/opentype/public/lm/'
for f in ('lmromandemi10-regular.otf', 'lmromandemi10-oblique.otf', 'lmroman10-bold.otf', 'lmroman10-regular.otf',
          'lmroman10-italic.otf'):
    fm.fontManager.addfont(LM + f)
DEMI = fm.FontProperties(fname=LM + 'lmromandemi10-regular.otf').get_name()
REG = fm.FontProperties(fname=LM + 'lmroman10-regular.otf').get_name()

matplotlib.rcParams.update({
    'font.family': 'serif', 'font.serif': [REG, 'DejaVu Serif'], 'font.size': 11,
    'mathtext.fontset': 'cm', 'mathtext.rm': DEMI, 'mathtext.it': DEMI + ':italic', 'mathtext.bf': DEMI + ':bold',
    'mathtext.cal': DEMI, 'axes.formatter.use_mathtext': True,
    'axes.labelsize': 12.5, 'axes.titlesize': 12, 'xtick.labelsize': 10, 'ytick.labelsize': 10, 'xtick.labelcolor': '#333333', 'ytick.labelcolor': '#333333',
    'legend.fontsize': 10, 'legend.frameon': False, 'axes.linewidth': 1.0,
    'xtick.major.width': 1.0, 'ytick.major.width': 1.0, 'xtick.minor.width': 0.7, 'ytick.minor.width': 0.7,
    'xtick.major.size': 4, 'ytick.major.size': 4, 'lines.linewidth': 1.6, 'grid.color': '#e3e3e3', 'grid.linewidth': 0.7,
    'svg.fonttype': 'path', 'savefig.facecolor': 'white', 'font.weight': 'normal',
})


# values, legends and their mathematics in Computer Modern; axis labels, titles and their mathematics in the
# demibold cut (the 'custom' math font set), so that they stand apart from the values on the ticks
from matplotlib.axes import Axes
_DEMI = fm.FontProperties(fname=LM + 'lmromandemi10-regular.otf')
def _demi(f):
    def g(self, label, *a, **k):
        if matplotlib.rcParams['font.family'][0] == 'serif' and 'fontproperties' not in k:
            k['math_fontfamily'] = 'custom'; k['fontproperties'] = _DEMI.copy(); k['fontproperties'].set_size(k.pop('fontsize', matplotlib.rcParams['axes.labelsize']))
        return f(self, label, *a, **k)
    return g
Axes.set_xlabel = _demi(Axes.set_xlabel); Axes.set_ylabel = _demi(Axes.set_ylabel); Axes.set_title = _demi(Axes.set_title)


def style(**over):
    """The paper's rcParams, with any per-figure overrides."""
    matplotlib.rcParams.update(over)
