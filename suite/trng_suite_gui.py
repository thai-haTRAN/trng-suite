#!/usr/bin/env python3
"""trng_suite_gui.py - window for the unified test suite (trng_suite.py).

    python trng_suite_gui.py

Choose the data file, its format, the parts to run and their parameters, then
press Run.  The tests run in a separate process, so the window stays
responsive and Stop can interrupt even the IID track (up to an hour).  The
results appear on four tabs: summary, plots, the Markdown report (identical to
the command line) and the log.  Reports can be saved as .md, .json and .png.

The computation is trng_suite.run_suite; tables and plots are in
trng_suite_view (no display needed, checked by trng_suite_gui_check.py).
"""
import multiprocessing as mp
import os
import queue
import sys
import time
import traceback

import tkinter as tk
from tkinter import filedialog, messagebox, ttk
from tkinter import font as tkfont

import matplotlib
matplotlib.use('TkAgg')
from matplotlib.backends.backend_tkagg import FigureCanvasTkAgg  # noqa: E402
from matplotlib.figure import Figure  # noqa: E402

HERE = os.path.dirname(os.path.abspath(sys.argv[0] if getattr(sys, 'frozen', False) else __file__))
if HERE not in sys.path:
    sys.path.insert(0, HERE)

import trng_suite as TS  # noqa: E402
import trng_suite_view as V  # noqa: E402

REF_HEIGHT = 1440

LABELS = {
    'en': dict(file='Data file', browse='Browse…', fmt='Format', fmt_msb='Bytes, MSB first',
               fmt_lsb='Bytes, LSB first', fmt_ascii="Text '0'/'1'", fmt_w='One W-bit sample per byte',
               w='W', parts='Parts', preset='Preset', p22='SP 800-22', n='Sequence length n',
               maxseq='Sequences', p90='SP 800-90B', skip='Skip t-Tuple/LRS', iidmax='IID samples',
               seed='Seed (a,b,c,d)', claim='Claimed H (online)', restart='Restart (3.1.4)',
               rowfile='Row file 1000×1000', riid='IID track', colperm='Column permutation as C code',
               hi='H_I', cond='Conditioning (3.1.5)', condspec='n_in,n_out,nw', hin='h_in', hprime="h'",
               hpfile="h' file", run='Run', stop='Stop', save_md='Save .md', save_json='Save .json',
               save_png='Save .png', tab_sum='Summary', tab_fig='Plots', tab_md='Report', tab_log='Log',
               col_part='Part', col_item='Item', col_val='Value', col_rule='Rule / expected',
               col_v='Verdict', ready='Ready', running='Running… %.0f s', done='Finished in %.1f s',
               stopped='Stopped', error='Error', nofile='No data file selected.', noparts='No part selected.',
               badnum='Invalid value: %s', hint='F5 run · Esc stop · Ctrl+S save report · F11 full screen',
               opt='Options'),
}

PARTS = [('22', 'SP 800-22'), ('90b', 'SP 800-90B non-IID'), ('iid', 'SP 800-90B IID'),
         ('ais31', 'AIS 31 T_irn'), ('online', 'RCT, APT, AIS 31 online')]


# ------------------------------------------------------------------ worker process
def _worker(file, opts, q):
    """Runs in its own process: progress lines and the result go through q."""
    try:
        rep = TS.run_suite(file, log=lambda s: q.put(('log', s)), **opts)
        q.put(('done', rep, TS.write_report(rep)))
    except TS.SuiteError as e:
        q.put(('error', str(e)))
    except Exception:
        q.put(('error', traceback.format_exc()))


# ------------------------------------------------------------------ screen
def enable_dpi():
    if sys.platform != 'win32':
        return
    import ctypes
    try:
        ctypes.windll.shcore.SetProcessDpiAwareness(2)
    except Exception:
        try:
            ctypes.windll.user32.SetProcessDPIAware()
        except Exception:
            pass


class SuiteWindow:
    def __init__(self, root):
        self.root, self.c = root, LABELS['en']
        self.rep = self.md = None
        self.proc = self.q = None
        self.t0 = 0.0
        self._fix_size()
        root.title(V.TEXT['en']['title'])
        self._build_ui()
        self._shortcuts()
        self._status(self.c['ready'])

    # -- size and fonts from the real screen (skill: screen-size portability)
    def _fix_size(self):
        r = self.root
        cao, rong = r.winfo_screenheight(), r.winfo_screenwidth()
        dpi = r.winfo_fpixels('1i') or 96.0
        self.scale = min(1.15, max(0.78, cao * 96.0 / dpi / REF_HEIGHT))
        r.tk.call('tk', 'scaling', dpi / 72.0)
        w, h = min(1500, int(rong * 0.94)), min(900, int(cao * 0.90))
        r.geometry('%dx%d+%d+%d' % (w, h, (rong - w) // 2, max(0, (cao - h) // 3)))
        r.minsize(1024, 600)
        matplotlib.rcParams.update({'font.size': 11.0 * self.scale, 'font.family': 'DejaVu Sans'})
        # rows of the summary table follow the font, so text is not clipped at high DPI
        ttk.Style(r).configure('Treeview', rowheight=tkfont.nametofont('TkDefaultFont').metrics('linespace') + 4)

    # -- layout: bottom blocks first, then the panes that take the rest
    def _build_ui(self):
        c = self.c
        ttk.Label(self.root, text=c['hint'], anchor='w', foreground='#555').pack(side='bottom', fill='x', padx=6)
        thanh = ttk.Frame(self.root)
        thanh.pack(side='bottom', fill='x', padx=6, pady=(2, 0))
        self.status_label = ttk.Label(thanh, anchor='w')
        self.status_label.pack(side='left', fill='x', expand=True)
        self.process = ttk.Progressbar(thanh, mode='determinate', length=160)
        self.process.pack(side='right')

        chia = ttk.PanedWindow(self.root, orient='horizontal')
        chia.pack(fill='both', expand=True, padx=6, pady=6)
        trai = self._scroll_frame(chia)
        phai = ttk.Frame(chia)
        chia.add(trai[0], weight=0)
        chia.add(phai, weight=1)
        self._options_panel(trai[1])
        self._show_result(phai)

    def _scroll_frame(self, cha):
        """A scrollable column, so no option row is clipped on a short screen."""
        vo = ttk.Frame(cha)
        # width in characters of the default font, so it follows the scaling
        cv = tk.Canvas(vo, highlightthickness=0, width=tkfont.nametofont('TkDefaultFont').measure('0') * 40)
        sb = ttk.Scrollbar(vo, orient='vertical', command=cv.yview)
        ruot = ttk.Frame(cv)
        ruot.bind('<Configure>', lambda e: cv.configure(scrollregion=cv.bbox('all')))
        cua = cv.create_window((0, 0), window=ruot, anchor='nw')
        # the option column always takes the visible width: nothing is clipped on the right
        cv.bind('<Configure>', lambda e: cv.itemconfigure(cua, width=e.width))
        cv.configure(yscrollcommand=sb.set)
        sb.pack(side='right', fill='y')
        cv.pack(side='left', fill='both', expand=True)
        cv.bind_all('<MouseWheel>', lambda e: cv.yview_scroll(int(-e.delta / 120), 'units'))
        return vo, ruot

    def _options_panel(self, o):
        c = self.c
        self.v = {}

        def group(title):
            f = ttk.LabelFrame(o, text=title, padding=4)
            f.pack(fill='x', pady=3, padx=2)
            return f

        def entry_box(f, key, label, default='', width=12, row=None):
            r = f.grid_size()[1] if row is None else row
            ttk.Label(f, text=label).grid(row=r, column=0, sticky='w')
            v = tk.StringVar(value=default)
            ttk.Entry(f, textvariable=v, width=width).grid(row=r, column=1, sticky='ew', padx=2)
            f.columnconfigure(1, weight=1)
            self.v[key] = v
            return v

        def file_box(f, key, label):
            r = f.grid_size()[1]
            if label:
                ttk.Label(f, text=label).grid(row=r, column=0, columnspan=2, sticky='w')
            hang = ttk.Frame(f)
            hang.grid(row=r + 1, column=0, columnspan=2, sticky='ew')
            v = tk.StringVar()
            ttk.Button(hang, text=c['browse'], command=lambda: self._choose_file(v)).pack(side='right', padx=2)
            ttk.Entry(hang, textvariable=v, width=18).pack(side='left', fill='x', expand=True)
            self.v[key] = v
            f.columnconfigure(1, weight=1)

        def choice_box(f, key, label, default=False):
            v = tk.BooleanVar(value=default)
            ttk.Checkbutton(f, text=label, variable=v).grid(row=f.grid_size()[1], column=0, columnspan=2, sticky='w')
            self.v[key] = v

        f = group(c['file'])
        file_box(f, 'file', '')
        f = group(c['fmt'])
        self.v['fmt'] = tk.StringVar(value='msb')
        for val, lab in (('msb', c['fmt_msb']), ('lsb', c['fmt_lsb']), ('ascii', c['fmt_ascii']),
                         ('w', c['fmt_w'])):
            ttk.Radiobutton(f, text=lab, value=val, variable=self.v['fmt']).grid(
                row=f.grid_size()[1], column=0, columnspan=2, sticky='w')
        self.v['w'] = tk.StringVar(value='8')
        r = f.grid_size()[1]
        ttk.Label(f, text='      ' + c['w']).grid(row=r, column=0, sticky='e')
        ttk.Spinbox(f, from_=1, to=8, textvariable=self.v['w'], width=4).grid(row=r, column=1, sticky='w')

        f = group(c['parts'])
        ttk.Label(f, text=c['preset']).grid(row=0, column=0, sticky='w')
        self.preset = ttk.Combobox(f, values=list(V.PRESETS), state='readonly', width=24)
        self.preset.grid(row=1, column=0, columnspan=2, sticky='ew')
        self.preset.bind('<<ComboboxSelected>>', lambda e: self._apply_preset(self.preset.get()))
        self.preset.set(next(iter(V.PRESETS)))
        for key, lab in PARTS:
            choice_box(f, 'part_' + key, lab, key in ('22', '90b', 'ais31', 'online'))

        f = group(c['p22'])
        entry_box(f, 'n', c['n'], '1000000')
        entry_box(f, 'max_seq', c['maxseq'], '1')
        f = group(c['p90'])
        choice_box(f, 'skip_tuple', c['skip'])
        entry_box(f, 'iid_max', c['iidmax'], '1000000')
        entry_box(f, 'seed', c['seed'], '', 18)
        entry_box(f, 'claim_h', c['claim'], '')
        f = group(c['restart'])
        file_box(f, 'restart', c['rowfile'])
        choice_box(f, 'restart_iid', c['riid'])
        choice_box(f, 'colperm_code', c['colperm'])
        entry_box(f, 'h_i', c['hi'], '')
        f = group(c['cond'])
        entry_box(f, 'cond', c['condspec'], '')
        entry_box(f, 'cond_hin', c['hin'], '')
        entry_box(f, 'cond_hprime', c['hprime'], '')
        file_box(f, 'cond_file', c['hpfile'])

        f = ttk.Frame(o)
        f.pack(fill='x', pady=6)
        self.run_button = ttk.Button(f, text=c['run'], command=self.run)
        self.run_button.pack(side='left', expand=True, fill='x', padx=2)
        self.stop_button = ttk.Button(f, text=c['stop'], command=self.stop, state='disabled')
        self.stop_button.pack(side='left', expand=True, fill='x', padx=2)
        f = ttk.Frame(o)
        f.pack(fill='x')
        for key, cmd in (('save_md', self.save_md), ('save_json', self.save_json), ('save_png', self.save_png)):
            ttk.Button(f, text=c[key], command=cmd).pack(side='left', expand=True, fill='x', padx=2)

    def _show_result(self, o):
        c = self.c
        self.num_entry = ttk.Notebook(o)
        self.num_entry.pack(fill='both', expand=True)
        # summary
        f = ttk.Frame(self.num_entry)
        cols = ('part', 'item', 'val', 'rule', 'v')
        self.table = ttk.Treeview(f, columns=cols, show='headings')
        for k, w in zip(cols, (16, 26, 16, 30, 16)):
            self.table.heading(k, text=c['col_' + k])
            self.table.column(k, width=int(w * 7 * self.scale), stretch=True, anchor='w')
        self.table.tag_configure('fail', foreground='#b00020')
        sb = ttk.Scrollbar(f, orient='vertical', command=self.table.yview)
        self.table.configure(yscrollcommand=sb.set)
        sb.pack(side='right', fill='y')
        self.table.pack(fill='both', expand=True)
        self.num_entry.add(f, text=c['tab_sum'])
        # plots
        f = ttk.Frame(self.num_entry)
        self.fig = Figure(figsize=(9.6, 4.4), dpi=96)
        self.canvas = FigureCanvasTkAgg(self.fig, master=f)
        self.canvas.get_tk_widget().pack(fill='both', expand=True)
        self.num_entry.add(f, text=c['tab_fig'])
        V.draw(self.fig, {})
        # report and log
        self.text_box = {}
        for key in ('tab_md', 'tab_log'):
            f = ttk.Frame(self.num_entry)
            t = tk.Text(f, wrap='none', font=('Consolas', int(9 * self.scale)))
            sy = ttk.Scrollbar(f, orient='vertical', command=t.yview)
            sx = ttk.Scrollbar(f, orient='horizontal', command=t.xview)
            t.configure(yscrollcommand=sy.set, xscrollcommand=sx.set)
            sy.pack(side='right', fill='y')
            sx.pack(side='bottom', fill='x')
            t.pack(fill='both', expand=True)
            self.num_entry.add(f, text=c[key])
            self.text_box[key] = t

    def _shortcuts(self):
        r = self.root
        r.bind('<F5>', lambda e: self.run())
        r.bind('<Escape>', lambda e: self.stop())
        r.bind('<Control-s>', lambda e: self.save_md())
        r.bind('<F11>', lambda e: r.attributes('-fullscreen', not r.attributes('-fullscreen')))

    # -- options
    def _choose_file(self, v):
        p = filedialog.askopenfilename()
        if p:
            v.set(p)

    def _apply_preset(self, ten):
        preset = V.PRESETS[ten]
        parts = preset.get('parts', '').split(',')
        for key, _ in PARTS:
            self.v['part_' + key].set(key in parts)
        for k, val in preset.items():
            if k != 'parts' and k in self.v:
                self.v[k].set(str(val))

    def options(self):
        """Dict for trng_suite.run_suite from the widgets; ValueError names a bad field."""
        g = lambda k: self.v[k].get().strip()

        def num_entry(k, kieu):
            s = g(k)
            if not s:
                return None
            try:
                return kieu(s)
            except ValueError:
                raise ValueError(self.c['badnum'] % s)
        parts = [k for k, _ in PARTS if self.v['part_' + k].get()]
        fmt = g('fmt')
        o = dict(parts=','.join(parts), ascii=fmt == 'ascii', lsb=fmt == 'lsb',
                 sample_bits=num_entry('w', int) if fmt == 'w' else None,
                 n=num_entry('n', int) or 10 ** 6, max_seq=num_entry('max_seq', int) or 1,
                 skip_tuple=self.v['skip_tuple'].get(), iid_max=num_entry('iid_max', int) or 0,
                 seed=g('seed') or None, claim_h=num_entry('claim_h', float),
                 restart=g('restart') or None, restart_iid=self.v['restart_iid'].get(),
                 restart_colperm='code' if self.v['colperm_code'].get() else 'columns',
                 h_i=num_entry('h_i', float), cond=g('cond') or None, cond_hin=num_entry('cond_hin', float),
                 cond_hprime=g('cond_hprime') or None, cond_file=g('cond_file') or None)
        return o

    # -- run in a separate process
    def run(self):
        if self.proc is not None:
            return
        f = self.v['file'].get().strip()
        if not f or not os.path.isfile(f):
            messagebox.showwarning(self.c['error'], self.c['nofile'])
            return
        try:
            o = self.options()
        except ValueError as e:
            messagebox.showwarning(self.c['error'], str(e))
            return
        if not o['parts'] and not o['restart'] and not o['cond']:
            messagebox.showwarning(self.c['error'], self.c['noparts'])
            return
        for t in self.text_box.values():
            t.delete('1.0', 'end')
        self._log('%s  %s\n%s' % (time.strftime('%H:%M:%S'), f, o))
        self.q = mp.get_context('spawn').Queue()
        self.proc = mp.get_context('spawn').Process(target=_worker, args=(f, o, self.q), daemon=True)
        self.t0 = time.perf_counter()
        self.proc.start()
        self.run_button.configure(state='disabled')
        self.stop_button.configure(state='normal')
        self.process.configure(mode='indeterminate')
        self.process.start(12)
        self.root.after(200, self._read_queue)

    def _read_queue(self):
        if self.proc is None:
            return
        try:
            while True:
                m = self.q.get_nowait()
                if m[0] == 'log':
                    self._log(m[1])
                elif m[0] == 'done':
                    self._done(m[1], m[2])
                    return
                else:
                    self._finish()
                    self._log(m[1])
                    self._status(self.c['error'])
                    messagebox.showerror(self.c['error'], m[1][-1500:])
                    return
        except queue.Empty:
            pass
        if not self.proc.is_alive() and self.q.empty():
            self._finish()
            self._status(self.c['error'])
            return
        self._status(self.c['running'] % (time.perf_counter() - self.t0))
        self.root.after(200, self._read_queue)

    def stop(self):
        if self.proc is not None and self.proc.is_alive():
            self.proc.terminate()
            self._finish()
            self._status(self.c['stopped'])

    def _finish(self):
        self.proc = None
        self.process.stop()
        self.process.configure(mode='determinate', value=0)
        self.run_button.configure(state='normal')
        self.stop_button.configure(state='disabled')

    def _done(self, rep, md):
        dt = time.perf_counter() - self.t0
        self._finish()
        self.rep, self.md = rep, md
        self.table.delete(*self.table.get_children())
        fail = {V.TEXT['en']['fail']}
        for row in V.summary_rows(rep):
            self.table.insert('', 'end', values=row, tags=('fail',) if row[4].split(' (')[0] in fail else ())
        for name, s in V.run_times(rep):
            self.table.insert('', 'end', values=('⏱', name, '%.1f s' % s, '', ''))
        self._fit_columns()
        V.draw(self.fig, rep)
        self.canvas.draw_idle()
        self.text_box['tab_md'].insert('1.0', md)
        self._status(self.c['done'] % dt)

    def _fit_columns(self):
        """Fit each summary column to its widest entry, so no value is cut off."""
        ft = tkfont.nametofont('TkDefaultFont')
        cols = self.table['columns']
        rows = [self.table.item(i, 'values') for i in self.table.get_children()]
        for j, k in enumerate(cols):
            w = max([ft.measure(self.table.heading(k, 'text'))] + [ft.measure(str(r[j])) for r in rows if j < len(r)])
            self.table.column(k, width=w + ft.measure('00'), stretch=False)

    def _log(self, s):
        t = self.text_box['tab_log']
        t.insert('end', s + '\n')
        t.see('end')

    def _status(self, s):
        self.status_label.configure(text=s)

    # -- saving
    def _save(self, ext, viet):
        if self.rep is None:
            return
        base = os.path.splitext(self.rep['meta']['file'])[0] + '_report' + ext
        p = filedialog.asksaveasfilename(defaultextension=ext, initialfile=base)
        if p:
            viet(p)

    def save_md(self):
        self._save('.md', lambda p: open(p, 'w', encoding='utf-8').write(self.md))

    def save_json(self):
        self._save('.json', lambda p: TS.write_report(self.rep, json_path=p))

    def save_png(self):
        self._save('.png', lambda p: self.fig.savefig(p, dpi=200))


def main():
    mp.freeze_support()
    enable_dpi()
    root = tk.Tk()
    try:
        SuiteWindow(root)
        root.mainloop()
    except Exception:
        # --windowed hides the console: keep the traceback next to the program
        with open(os.path.join(HERE, 'trng_suite_gui_error.log'), 'a', encoding='utf-8') as f:
            f.write(time.strftime('%Y-%m-%d %H:%M:%S\n') + traceback.format_exc())
        raise


if __name__ == '__main__':
    main()
