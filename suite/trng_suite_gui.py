#!/usr/bin/env python3
"""trng_suite_gui.py - window for the unified test suite (trng_suite.py).

    python trng_suite_gui.py

Choose the data file and its format, tick the test suites, then press Run.
F1 or the Help button explains the options and how to read the results, and
each option shows a one-line hint when the mouse rests on it.
The tests run in a separate process, so the window stays responsive and Stop
interrupts a long run.  The results appear on three tabs: the summary table,
two plots (SP 800-22 p-values, SP 800-90B estimators) and the full report.
The plots can be saved as .png.

The computation is trng_suite.run_suite; tables and plots are in
trng_suite_view (no display needed).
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

C = dict(file='Data file', browse='Browse…', fmt='Format', fmt_msb='Bytes, MSB first',
         fmt_lsb='Bytes, LSB first', fmt_ascii="Text '0'/'1'", fmt_w='One W-bit sample per byte',
         w='W', parts='Test suites', maxseq='SP 800-22 sequences of 10^6 bits',
         run='Run', stop='Stop', save_png='Save plots (.png)',
         tab_sum='Summary', tab_fig='Plots', tab_md='Report',
         col_part='Part', col_item='Item', col_val='Value', col_rule='Rule / expected', col_v='Verdict',
         ready='Ready', running='Running… %.0f s', done='Finished in %.1f s', stopped='Stopped',
         error='Error', nofile='No data file selected.', noparts='No test suite selected.',
         badnum='Invalid value: %s', help='Help (F1)', help_title='Help',
         hint='F1 help · F5 run · Esc stop · F11 full screen')

# One-line hints shown when the mouse rests on an option.
TIPS = {
    'file': 'The file to test. Its format is set below.',
    'msb': 'Each byte gives 8 bits, most significant first: 0x80 is read as 1000 0000.',
    'lsb': 'Each byte gives 8 bits, least significant first: 0x80 is read as 0000 0001.',
    'ascii': "A text file of the characters '0' and '1'. All other characters are ignored.",
    'w': 'Each byte holds one sample in its low W bits, as ea_non_iid reads it.',
    '22': 'The 15 tests of NIST SP 800-22r1a on sequences of 10^6 bits.',
    '90b': 'The entropy estimators of NIST SP 800-90B (non-IID track), on at least 10^6 samples.',
    'ais31': 'The tests T1 to T4 of BSI AIS 31 v3.0 on 2,040,000 bits.',
    'max_seq': 'How many consecutive sequences of 10^6 bits SP 800-22 tests (at most file bits / 10^6).',
    'run': 'Start the selected tests (F5).',
    'stop': 'Interrupt a running test (Esc).',
    'save_png': 'Save the two plots of the Plots tab as a PNG file.',
}

HELP = '''\
TRNG-SUITE %(version)s
Unified test suite for NIST SP 800-22, NIST SP 800-90B and BSI AIS 31

Authors      %(authors)s
             %(affiliation)s
Contact      %(contact)s
Source       %(url)s
License      MIT
Reference    T.-H. Tran and K.-H. Pham, "Unifying the NIST SP 800-22,
             SP 800-90B, and BSI AIS 31 Test Suites: Practical
             Considerations for the Original Tools", submitted.

1. DATA FILE AND FORMAT

The format must match the way the file was written. A wrong choice still
gives results, but they describe different bits, so check it first.

  Bytes, MSB first    Each byte gives 8 bits, most significant bit first.
                      The byte 0x80 is read as 1 0 0 0 0 0 0 0.
                      This is the usual format of a binary capture.
  Bytes, LSB first    Each byte gives 8 bits, least significant bit first.
                      The byte 0x80 is read as 0 0 0 0 0 0 0 1.
  Text '0'/'1'        A text file of the characters 0 and 1. Spaces, line
                      breaks and other characters are ignored.
  One W-bit sample    Each byte holds one sample in its low W bits (W = 1
  per byte            to 8), as the NIST tool ea_non_iid reads it. Use this
                      for the raw samples of a noise source. SP 800-90B
                      then estimates the entropy per sample, and the other
                      tests use the W bits of each sample, MSB first.

2. TEST SUITES AND THE DATA THEY NEED

  NIST SP 800-22      15 statistical tests on sequences of 10^6 bits.
                      "SP 800-22 sequences" sets how many consecutive
                      sequences are tested. The file must hold at least
                      that many times 10^6 bits.
  NIST SP 800-90B     Estimators of min-entropy (non-IID track), which need
                      10^6 samples. For binary data, the 10 estimators run
                      on the first 10^6 bits and H_min is the smallest
                      estimate. For W-bit samples, 7 estimators run on the
                      samples and 10 on the first 10^6 bits, and H_min per
                      sample is the smaller result, as in ea_non_iid.
  BSI AIS 31 T_irn    Tests T1 to T4 of AIS 31 v3.0 on 2,040,000 bits.

A suite is skipped, with the reason in the Verdict column, when the file is
too short for it.

3. READING THE SUMMARY

  Pass / Fail         The test accepted or rejected the data at the level
                      of the standard (alpha = 0.01 for SP 800-22).
  -- (dash)           There is no single verdict. For SP 800-22 tests with
                      several p-values (non-overlapping template, random
                      excursions, ...), "3/148 p-values < alpha (expected
                      1.48)" compares how many fall below 0.01 with how many
                      a random sequence would give. A count close to the
                      expected one is normal. For SP 800-90B, each row is
                      an entropy estimate, not a test.
  H_min               The SP 800-90B min-entropy in bit per bit (or bit per
                      sample). It is a lower bound, close to 1 bit per bit
                      for an ideal binary source.
  ref / fix           SP 800-22 is computed twice. "ref" reproduces NIST STS
                      2.1.2, "fix" uses the exact constants of the standard.
                      "(ref != fix)" marks a test whose two values differ.
  Skipped             The file is too short for this suite.

With one sequence, about 1 test in 100 fails SP 800-22 for an ideal source.
A single failure is therefore not by itself evidence of a defect.

4. PLOTS

  Left                The smallest p-value of each SP 800-22 test, for both
                      ref and fix. Points left of the dashed line at 0.01
                      are failures.
  Right               The SP 800-90B estimates. The dashed line is H_min.

5. NOTE

Passing these tests is a sanity check, not evidence of entropy (AIS 31 par.
889, 906; SP 800-90B 4.1). The entropy claim of a physical TRNG rests on its
stochastic model. The Report tab holds every value, and the command line
(trng_suite.py) also runs the IID track, the restart and conditioning tests
and the online tests.

Source code and documentation: %(url)s
''' % dict(version=TS.VERSION, authors=TS.AUTHORS, affiliation=TS.AFFILIATION.replace(', Le', ',\n             Le'),
           contact=TS.CONTACT, url=TS.URL)


class Tooltip:
    """A one-line hint shown while the mouse rests on a widget."""

    def __init__(self, widget, text, delay=500):
        self.w, self.text, self.delay = widget, text, delay
        self.job = self.tip = None
        widget.bind('<Enter>', self._schedule, add='+')
        widget.bind('<Leave>', self._hide, add='+')
        widget.bind('<ButtonPress>', self._hide, add='+')

    def _schedule(self, _e=None):
        self._hide()
        self.job = self.w.after(self.delay, self._show)

    def _show(self):
        x = self.w.winfo_rootx() + 12
        y = self.w.winfo_rooty() + self.w.winfo_height() + 4
        self.tip = tk.Toplevel(self.w)
        self.tip.wm_overrideredirect(True)
        self.tip.wm_geometry('+%d+%d' % (x, y))
        tk.Label(self.tip, text=self.text, background='#ffffe0', relief='solid', borderwidth=1,
                 justify='left', wraplength=420, padx=4, pady=2).pack()

    def _hide(self, _e=None):
        if self.job:
            self.w.after_cancel(self.job)
            self.job = None
        if self.tip:
            self.tip.destroy()
            self.tip = None

# The three suites offered in the window.  The command line (trng_suite.py)
# also runs the SP 800-90B IID track and the online tests.
PARTS = [('22', 'NIST SP 800-22'), ('90b', 'NIST SP 800-90B (non-IID track)'), ('ais31', 'BSI AIS 31 (T_irn)')]


# ------------------------------------------------------------------ report tab
def align_tables(md):
    """The Markdown report as plain text for the Report tab: every table is
    padded into aligned columns, and ** emphasis is dropped.  The saved .md
    file is not affected."""
    out, block = [], []

    def flush():
        rows = [[c.strip() for c in ln.strip().strip('|').split('|')] for ln in block]
        rows = [r for r in rows if not all(set(c) <= set('-: ') and c for c in r)]
        if not rows:
            return
        n = max(len(r) for r in rows)
        rows = [r + [''] * (n - len(r)) for r in rows]
        width = [max(len(r[j]) for r in rows) for j in range(n)]

        def num(c):
            try:
                float(c.replace(',', '').replace('e', 'E', 1).rstrip('%'))
                return True
            except ValueError:
                return False

        right = any(rows[0])           # header row present: numbers right-aligned

        def fmt(r):
            return '  '.join(c.rjust(width[j]) if right and num(c) else c.ljust(width[j])
                             for j, c in enumerate(r)).rstrip()
        hdr = rows[0] if any(rows[0]) else None
        body = rows[1:] if hdr is not None else rows[1:]
        if hdr is not None:
            out.append(fmt(hdr))
            out.append('  '.join('-' * w for w in width))
        out.extend(fmt(r) for r in body)

    for ln in md.splitlines():
        if ln.lstrip().startswith('|'):
            block.append(ln)
            continue
        if block:
            flush()
            block = []
        out.append(ln.replace('**', ''))
    if block:
        flush()
    return '\n'.join(out) + '\n'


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
        self.root = root
        self.rep = None
        self.proc = self.q = None
        self.t0 = 0.0
        self._fix_size()
        root.title('trng-suite %s  -  %s' % (TS.VERSION, V.TEXT['en']['title']))
        self._build_ui()
        self._shortcuts()
        self._status(C['ready'])

    def _fix_size(self):
        r = self.root
        h_scr, w_scr = r.winfo_screenheight(), r.winfo_screenwidth()
        dpi = r.winfo_fpixels('1i') or 96.0
        self.scale = min(1.15, max(0.78, h_scr * 96.0 / dpi / REF_HEIGHT))
        r.tk.call('tk', 'scaling', dpi / 72.0)
        w, h = min(1400, int(w_scr * 0.94)), min(860, int(h_scr * 0.90))
        r.geometry('%dx%d+%d+%d' % (w, h, (w_scr - w) // 2, max(0, (h_scr - h) // 3)))
        r.minsize(1024, 600)
        matplotlib.rcParams.update({'font.size': 11.0 * self.scale, 'font.family': 'DejaVu Sans'})
        ttk.Style(r).configure('Treeview', rowheight=tkfont.nametofont('TkDefaultFont').metrics('linespace') + 4)

    # -- layout: bottom blocks first, then the panes that take the rest
    def _build_ui(self):
        foot = ttk.Frame(self.root)
        foot.pack(side='bottom', fill='x', padx=6)
        ttk.Label(foot, text=C['hint'], anchor='w', foreground='#555').pack(side='left')
        ttk.Label(foot, text='trng-suite %s  \u00a9 2026 %s, Le Quy Don Technical University'
                  % (TS.VERSION, TS.AUTHORS), anchor='e', foreground='#555').pack(side='right')
        bar = ttk.Frame(self.root)
        bar.pack(side='bottom', fill='x', padx=6, pady=(2, 0))
        self.status_label = ttk.Label(bar, anchor='w')
        self.status_label.pack(side='left', fill='x', expand=True)
        self.progress = ttk.Progressbar(bar, mode='determinate', length=160)
        self.progress.pack(side='right')

        panes = ttk.PanedWindow(self.root, orient='horizontal')
        panes.pack(fill='both', expand=True, padx=6, pady=6)
        left = ttk.Frame(panes)
        right = ttk.Frame(panes)
        panes.add(left, weight=0)
        panes.add(right, weight=1)
        self._options_panel(left)
        self._result_panel(right)

    def _options_panel(self, o):
        self.v = {}

        def group(title):
            f = ttk.LabelFrame(o, text=title, padding=4)
            f.pack(fill='x', pady=3, padx=2)
            return f

        f = group(C['file'])
        row = ttk.Frame(f)
        row.pack(fill='x')
        self.v['file'] = tk.StringVar()
        b = ttk.Button(row, text=C['browse'], command=self._choose_file)
        b.pack(side='right', padx=2)
        e = ttk.Entry(row, textvariable=self.v['file'], width=30)
        e.pack(side='left', fill='x', expand=True)
        Tooltip(b, TIPS['file'])
        Tooltip(e, TIPS['file'])

        f = group(C['fmt'])
        self.v['fmt'] = tk.StringVar(value='msb')
        for val, lab in (('msb', C['fmt_msb']), ('lsb', C['fmt_lsb']), ('ascii', C['fmt_ascii']),
                         ('w', C['fmt_w'])):
            rb = ttk.Radiobutton(f, text=lab, value=val, variable=self.v['fmt'])
            rb.pack(anchor='w')
            Tooltip(rb, TIPS[val])
        row = ttk.Frame(f)
        row.pack(anchor='w', padx=(24, 0))
        ttk.Label(row, text=C['w']).pack(side='left')
        self.v['w'] = tk.StringVar(value='8')
        sp = ttk.Spinbox(row, from_=1, to=8, textvariable=self.v['w'], width=4)
        sp.pack(side='left', padx=4)
        Tooltip(sp, TIPS['w'])

        f = group(C['parts'])
        for key, lab in PARTS:
            self.v['part_' + key] = tk.BooleanVar(value=True)
            cb = ttk.Checkbutton(f, text=lab, variable=self.v['part_' + key])
            cb.pack(anchor='w')
            Tooltip(cb, TIPS[key])
        row = ttk.Frame(f)
        row.pack(anchor='w', pady=(4, 0))
        lb = ttk.Label(row, text=C['maxseq'])
        lb.pack(side='left')
        self.v['max_seq'] = tk.StringVar(value='1')
        sp = ttk.Spinbox(row, from_=1, to=1000, textvariable=self.v['max_seq'], width=6)
        sp.pack(side='left', padx=4)
        Tooltip(lb, TIPS['max_seq'])
        Tooltip(sp, TIPS['max_seq'])

        f = ttk.Frame(o)
        f.pack(fill='x', pady=6)
        self.run_button = ttk.Button(f, text=C['run'], command=self.run)
        self.run_button.pack(side='left', expand=True, fill='x', padx=2)
        self.stop_button = ttk.Button(f, text=C['stop'], command=self.stop, state='disabled')
        self.stop_button.pack(side='left', expand=True, fill='x', padx=2)
        b = ttk.Button(o, text=C['save_png'], command=self.save_png)
        b.pack(fill='x', padx=2)
        Tooltip(self.run_button, TIPS['run'])
        Tooltip(self.stop_button, TIPS['stop'])
        Tooltip(b, TIPS['save_png'])
        ttk.Button(o, text=C['help'], command=self.show_help).pack(fill='x', padx=2, pady=(4, 0))

    def _result_panel(self, o):
        self.tabs = ttk.Notebook(o)
        self.tabs.pack(fill='both', expand=True)
        f = ttk.Frame(self.tabs)
        cols = ('part', 'item', 'val', 'rule', 'v')
        self.table = ttk.Treeview(f, columns=cols, show='headings')
        for k, w in zip(cols, (16, 26, 16, 30, 16)):
            self.table.heading(k, text=C['col_' + k])
            self.table.column(k, width=int(w * 7 * self.scale), stretch=True, anchor='w')
        self.table.tag_configure('fail', foreground='#b00020')
        sb = ttk.Scrollbar(f, orient='vertical', command=self.table.yview)
        self.table.configure(yscrollcommand=sb.set)
        sb.pack(side='right', fill='y')
        self.table.pack(fill='both', expand=True)
        self.tabs.add(f, text=C['tab_sum'])
        f = ttk.Frame(self.tabs)
        self.fig = Figure(figsize=(9.6, 4.4), dpi=96)
        self.canvas = FigureCanvasTkAgg(self.fig, master=f)
        self.canvas.get_tk_widget().pack(fill='both', expand=True)
        self.tabs.add(f, text=C['tab_fig'])
        V.draw(self.fig, {})
        f = ttk.Frame(self.tabs)
        self.report = tk.Text(f, wrap='none', font=self._mono_font(10))
        sy = ttk.Scrollbar(f, orient='vertical', command=self.report.yview)
        sx = ttk.Scrollbar(f, orient='horizontal', command=self.report.xview)
        self.report.configure(yscrollcommand=sy.set, xscrollcommand=sx.set)
        sy.pack(side='right', fill='y')
        sx.pack(side='bottom', fill='x')
        self.report.pack(fill='both', expand=True)
        self.tabs.add(f, text=C['tab_md'])

    def _shortcuts(self):
        r = self.root
        r.bind('<F1>', lambda e: self.show_help())
        r.bind('<F5>', lambda e: self.run())
        r.bind('<Escape>', lambda e: self.stop())
        r.bind('<F11>', lambda e: r.attributes('-fullscreen', not r.attributes('-fullscreen')))

    def _mono_font(self, size):
        """A monospaced font that stays readable: Consolas where Windows has it,
        never below `size` points however small the screen."""
        fam = 'Consolas' if 'Consolas' in tkfont.families(self.root) else 'DejaVu Sans Mono'
        if fam not in tkfont.families(self.root):
            fam = tkfont.nametofont('TkFixedFont').actual('family')
        return tkfont.Font(root=self.root, family=fam, size=max(size, round(size * self.scale)))

    def show_help(self):
        """Read-only help window; a second F1 brings the open one to the front."""
        w = getattr(self, 'help_window', None)
        if w is not None and w.winfo_exists():
            w.deiconify()
            w.lift()
            return
        w = self.help_window = tk.Toplevel(self.root)
        w.title(C['help_title'])
        ft = self._mono_font(11)
        lines = HELP.count('\n') + 1
        txt = tk.Text(w, wrap='none', font=ft, width=80, height=min(40, lines), padx=8, pady=6)
        sb = ttk.Scrollbar(w, orient='vertical', command=txt.yview)
        txt.configure(yscrollcommand=sb.set)
        sb.pack(side='right', fill='y')
        txt.pack(fill='both', expand=True)
        txt.insert('1.0', HELP)
        txt.configure(state='disabled')
        w.bind('<Escape>', lambda e: w.destroy())
        w.bind('<F1>', lambda e: w.lift())

    def _choose_file(self):
        p = filedialog.askopenfilename()
        if p:
            self.v['file'].set(p)

    def options(self):
        """Dict for trng_suite.run_suite; every other option keeps its default."""
        def integer(k):
            s = self.v[k].get().strip()
            try:
                return int(s)
            except ValueError:
                raise ValueError(C['badnum'] % s)
        fmt = self.v['fmt'].get()
        parts = [k for k, _ in PARTS if self.v['part_' + k].get()]
        max_seq = integer('max_seq')
        if max_seq < 1:
            raise ValueError(C['badnum'] % max_seq)
        return dict(parts=','.join(parts), ascii=fmt == 'ascii', lsb=fmt == 'lsb',
                    sample_bits=integer('w') if fmt == 'w' else None, max_seq=max_seq)

    # -- run in a separate process
    def run(self):
        if self.proc is not None:
            return
        f = self.v['file'].get().strip()
        if not f or not os.path.isfile(f):
            messagebox.showwarning(C['error'], C['nofile'])
            return
        try:
            o = self.options()
        except ValueError as e:
            messagebox.showwarning(C['error'], str(e))
            return
        if not o['parts']:
            messagebox.showwarning(C['error'], C['noparts'])
            return
        self.report.delete('1.0', 'end')
        self.q = mp.get_context('spawn').Queue()
        self.proc = mp.get_context('spawn').Process(target=_worker, args=(f, o, self.q), daemon=True)
        self.t0 = time.perf_counter()
        self.proc.start()
        self.run_button.configure(state='disabled')
        self.stop_button.configure(state='normal')
        self.progress.configure(mode='indeterminate')
        self.progress.start(12)
        self.root.after(200, self._read_queue)

    def _read_queue(self):
        if self.proc is None:
            return
        try:
            while True:
                m = self.q.get_nowait()
                if m[0] == 'done':
                    self._done(m[1], m[2])
                    return
                if m[0] == 'error':
                    self._finish()
                    self._status(C['error'])
                    messagebox.showerror(C['error'], m[1][-1500:])
                    return
        except queue.Empty:
            pass
        if not self.proc.is_alive() and self.q.empty():
            self._finish()
            self._status(C['error'])
            return
        self._status(C['running'] % (time.perf_counter() - self.t0))
        self.root.after(200, self._read_queue)

    def stop(self):
        if self.proc is not None and self.proc.is_alive():
            self.proc.terminate()
            self._finish()
            self._status(C['stopped'])

    def _finish(self):
        self.proc = None
        self.progress.stop()
        self.progress.configure(mode='determinate', value=0)
        self.run_button.configure(state='normal')
        self.stop_button.configure(state='disabled')

    def _done(self, rep, md):
        dt = time.perf_counter() - self.t0
        self._finish()
        self.rep = rep
        self.table.delete(*self.table.get_children())
        fail = {V.TEXT['en']['fail']}
        for row in V.summary_rows(rep):
            self.table.insert('', 'end', values=row, tags=('fail',) if row[4].split(' (')[0] in fail else ())
        self._fit_columns()
        V.draw(self.fig, rep)
        self.canvas.draw_idle()
        self.report.insert('1.0', align_tables(md))
        self._status(C['done'] % dt)

    def _fit_columns(self):
        ft = tkfont.nametofont('TkDefaultFont')
        cols = self.table['columns']
        rows = [self.table.item(i, 'values') for i in self.table.get_children()]
        for j, k in enumerate(cols):
            w = max([ft.measure(self.table.heading(k, 'text'))] + [ft.measure(str(r[j])) for r in rows if j < len(r)])
            self.table.column(k, width=w + ft.measure('00'), stretch=False)

    def _status(self, s):
        self.status_label.configure(text=s)

    def save_png(self):
        if self.rep is None:
            return
        base = os.path.splitext(self.rep['meta']['file'])[0] + '_plots.png'
        p = filedialog.asksaveasfilename(defaultextension='.png', initialfile=base)
        if p:
            self.fig.savefig(p, dpi=200)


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
