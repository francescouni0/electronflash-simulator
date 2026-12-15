"""Palette and native Tk styles for the workstation interface."""
from tkinter import ttk

BG = '#c7c9c9'
SURFACE = '#dbdddd'
FIELD = '#f1f3f3'
TEXT = '#21272b'
MUTED = '#485258'
BORDER = '#696f73'
HIGHLIGHT = '#f5f6f6'
ACCENT = '#12646b'
CYAN = '#00e5ed'
TINT = '#afd7d8'
MAGENTA = '#f574c6'
TITLE_BG = '#363e43'
TITLE_TEXT = '#edf0f0'
VIEW_BG = '#151a1c'
UI_FONT = ('DejaVu Sans', 9)
MONO_FONT = ('DejaVu Sans Mono', 9)

CT_VIEWPORT = {
    'surround': TITLE_BG, 'background': VIEW_BG, 'text': TITLE_TEXT,
    'border': BORDER, 'beam': CYAN, 'acrylic': '#b58cc4', 'water': '#3b8c9f',
}
CT_STRUCTURE_COLORS = {'Body': '#b5c0bd', 'Target': MAGENTA}


def fit_window(window, width, height, minimum=(960, 620)):
    """Leave room for window decorations and the desktop task bar."""
    width = min(width, max(1, window.winfo_screenwidth() - 24))
    height = min(height, max(1, window.winfo_screenheight() - 72))
    window.geometry(f'{width}x{height}')
    window.minsize(min(width, minimum[0]), min(height, minimum[1]))


def apply_theme(root):
    style = ttk.Style(root)
    style.theme_use('clam')
    root.configure(background=BG)
    root.option_add('*Menu.background', SURFACE)
    root.option_add('*Menu.foreground', TEXT)
    root.option_add('*Menu.activeBackground', TINT)
    root.option_add('*Menu.activeForeground', TEXT)
    root.option_add('*Menu.font', UI_FONT)
    root.option_add('*Listbox.background', FIELD)
    root.option_add('*Listbox.foreground', TEXT)
    root.option_add('*Listbox.selectBackground', TINT)
    root.option_add('*Listbox.selectForeground', TEXT)
    style.configure('.', font=UI_FONT, background=SURFACE, foreground=TEXT, focuscolor=ACCENT)
    style.configure('App.TFrame', background=BG)
    style.configure('Toolbar.TFrame', background=BG, relief='raised', borderwidth=1)
    style.configure('Viewport.TFrame', background=TITLE_BG, relief='sunken', borderwidth=2)
    style.configure('Status.TLabel', background=FIELD, relief='sunken', borderwidth=1, padding=(7, 3))
    style.configure('Muted.TLabel', foreground=MUTED)
    style.configure('Heading.TLabel', font=('DejaVu Sans', 10, 'bold'))

    style.configure('TLabelframe', bordercolor=BORDER, lightcolor=HIGHLIGHT,
                    darkcolor=BORDER, relief='groove', borderwidth=2)
    style.configure('TLabelframe.Label', font=(*UI_FONT, 'bold'), foreground=TEXT)
    for widget in ('TButton', 'TMenubutton'):
        style.configure(widget, padding=(8, 3), background=SURFACE, relief='raised',
                        borderwidth=2, bordercolor=BORDER, lightcolor=HIGHLIGHT, darkcolor=BORDER)
        style.map(widget, background=[('disabled', BG), ('pressed', TINT), ('active', FIELD)],
                  relief=[('pressed', 'sunken')], foreground=[('disabled', '#5a6368')])
    style.configure('Run.TButton', background=TINT, bordercolor=ACCENT, font=(*UI_FONT, 'bold'))
    style.map('Run.TButton', background=[('disabled', BG), ('pressed', '#8ebabc'), ('active', '#c3e7e7')])
    style.configure('Danger.TButton', foreground='#8b2469')

    for widget in ('TEntry', 'TCombobox'):
        style.configure(widget, fieldbackground=FIELD, bordercolor=BORDER,
                        lightcolor=BORDER, darkcolor=HIGHLIGHT, padding=(4, 3),
                        selectbackground=TINT, selectforeground=TEXT)
        style.map(widget, bordercolor=[('focus', ACCENT)], fieldbackground=[('readonly', FIELD)])
    style.configure('Number.TEntry', font=MONO_FONT)

    style.configure('TNotebook', borderwidth=1, bordercolor=BORDER, tabmargins=(2, 2, 0, 0))
    style.configure('TNotebook.Tab', padding=(11, 4), background=BG, bordercolor=BORDER,
                    lightcolor=HIGHLIGHT, darkcolor=BORDER)
    style.map('TNotebook.Tab', background=[('selected', TINT), ('active', FIELD)],
              bordercolor=[('selected', ACCENT)])
    style.configure('Treeview', rowheight=23, fieldbackground=FIELD, background=FIELD,
                    borderwidth=1, bordercolor=BORDER)
    style.configure('Treeview.Heading', background=SURFACE, foreground=TEXT, padding=(5, 3))
    style.map('Treeview', background=[('selected', TINT)], foreground=[('selected', TEXT)])
    style.configure('Horizontal.TProgressbar', background=ACCENT, troughcolor=BG, borderwidth=1)
