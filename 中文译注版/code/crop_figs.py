"""从原书 PDF 截取图表（300 dpi PNG），供译注版引用。

用法：python3 code/crop_figs.py
坐标单位为 PDF 点（pt），页码为按章拆分 PDF 中的页序（从 1 开始）。
"""
import glob
from pathlib import Path

import fitz  # PyMuPDF
from PIL import Image, ImageChops

ROOT = Path(__file__).resolve().parents[1]
SRC = ROOT.parent / 'Survival Analysis（第3版）_按章拆分'
OUT = ROOT / 'figures' / 'orig'

# (输出名, 章文件前缀, 页序, (x0, y0, x1, y1))
SPECS = [
    # ---- 第 1 章 ----
    ('c1_rightcens', '01', 7, (55, 455, 225, 595)),
    ('c1_leftcens', '01', 8, (55, 104, 225, 180)),
    ('c1_intervalcens', '01', 8, (55, 318, 225, 405)),
    ('c1_S_theory', '01', 10, (55, 60, 225, 200)),
    ('c1_S_practice', '01', 10, (55, 312, 225, 440)),
    ('c1_speedometer', '01', 11, (90, 195, 210, 330)),
    ('c1_hazard3', '01', 13, (55, 180, 200, 300)),
    ('c1_hazard_ex1', '01', 13, (55, 440, 215, 555)),
    ('c1_hazard_ex234', '01', 14, (55, 60, 215, 385)),
    ('c1_goal1', '01', 16, (55, 195, 225, 300)),
    ('c1_goal2', '01', 16, (55, 312, 225, 405)),
    ('c1_km_book', '01', 29, (55, 375, 225, 555)),
    ('c1_median', '01', 30, (55, 55, 225, 190)),
    ('c1_confounding', '01', 31, (55, 60, 225, 335)),
    ('c1_interaction', '01', 31, (55, 470, 225, 600)),
    ('c1_ex17', '01', 51, (195, 276, 370, 378)),
    ('c1_ex18', '01', 51, (195, 428, 375, 527)),
    # ---- 第 2 章 ----
    ('c2_km_placebo_book', '02', 9, (55, 82, 225, 232)),
    ('c2_km_trt_table_book', '02', 11, (55, 60, 225, 345)),
    ('c2_km_both_book', '02', 11, (55, 382, 225, 529)),
    ('c2_vets_ps_book', '02', 19, (55, 60, 225, 425)),
    ('c2_ci_book', '02', 25, (55, 518, 229, 618)),
    ('c2_test_clinic', '12', 5, (206, 212, 460, 340)),
    ('c2_test_dose', '12', 5, (206, 515, 460, 665)),
    # ---- 第 3 章 ----
    ('c3_adj_book', '03', 11, (55, 364, 225, 547)),
    ('c3_hazcross_book', '03', 29, (55, 392, 225, 600)),
    ('c3_leftcensA_book', '03', 36, (55, 566, 227, 668)),
    ('c3_trunc_book', '03', 37, (55, 188, 232, 292)),
    ('c3_model4_book', '03', 44, (55, 66, 232, 140)),
    ('c3_model5_book', '03', 44, (55, 406, 232, 460)),
    # ---- 第 4 章 ----
    ('c4_overview_book', '04', 6, (55, 60, 225, 364)),
    ('c4_sketch_book', '04', 11, (55, 382, 225, 630)),
    ('c4_loglog_km_book', '04', 12, (55, 62, 225, 428)),
    ('c4_six_book', '04', 14, (55, 62, 225, 287)),
    ('c4_oe_rx_book', '04', 17, (55, 62, 225, 242)),
    ('c4_oe_sex_book', '04', 18, (55, 62, 225, 242)),
    ('c4_test_q2', '04', 35, (192, 168, 358, 250)),
    ('c4_test_q3', '04', 35, (192, 478, 358, 564)),
    ('c4_test_q4', '04', 36, (192, 146, 449, 249)),
    # ---- 第 5 章 ----
    ('c5_test_noint', '05', 36, (196, 80, 414, 188)),
    ('c5_test_int', '05', 37, (196, 116, 417, 225)),
    # ---- 第 6 章 ----
    ('c6_addicts_adj_book', '06', 21, (55, 86, 225, 262)),
    ('c6_addicts_ci_book', '06', 22, (55, 455, 225, 528)),
    ('c6_addicts_adj2_book', '06', 22, (55, 560, 225, 662)),
    ('c6_ht_book', '06', 26, (55, 298, 225, 412)),
    ('c6_test_loglog', '06', 45, (55, 225, 450, 372)),
    ('c7_st_book', '07', 5, (62, 372, 214, 636)),
    ('c7_dogs_book', '07', 10, (58, 166, 220, 308)),
    ('c7_aft_groups_book', '07', 12, (58, 62, 220, 176)),
    ('c7_wb_loglog_book', '07', 17, (58, 462, 220, 620)),
    ('c7_ll_odds_book', '07', 23, (58, 420, 218, 568)),
    ('c7_unc_hazard_book', '07', 44, (57, 102, 220, 256)),
    ('c7_frail4_book', '07', 44, (58, 329, 218, 462)),
    # ---- 第 8 章 ----
    ('c8_fig81_book', '08', 35, (55, 525, 225, 642)),
    ('c8_fig82_book', '08', 36, (55, 58, 225, 177)),
    ('c8_fig83_book', '08', 36, (55, 213, 225, 332)),
    ('c8_gap_book', '08', 13, (55, 80, 225, 125)),
    # ---- 第 9 章 ----
    ('c9_cic_hypo_book', '09', 25, (55, 522, 225, 640)),
    ('c9_byar_cic_book', '09', 26, (55, 470, 225, 598)),
    ('c9_cpc_hypo_book', '09', 30, (55, 566, 225, 682)),
    ('c9_byar_cpc_book', '09', 31, (55, 78, 225, 214)),
    # ---- 第 10 章 ----
    ('c10_entry_book', '10', 6, (55, 268, 225, 440)),
    ('c10_accrual_book', '10', 9, (55, 452, 225, 580)),
]


def trim(im, pad=8):
    bg = Image.new(im.mode, im.size, (255, 255, 255))
    box = ImageChops.difference(im, bg).getbbox()
    if not box:
        return im
    x0, y0, x1, y1 = box
    return im.crop((max(x0 - pad, 0), max(y0 - pad, 0),
                    min(x1 + pad, im.width), min(y1 + pad, im.height)))


def main(only=None):
    OUT.mkdir(parents=True, exist_ok=True)
    docs = {}
    for name, ch, page, rect in SPECS:
        if only and not name.startswith(only):
            continue
        if ch not in docs:
            docs[ch] = fitz.open(glob.glob(str(SRC / f'{ch}_*.pdf'))[0])
        pix = docs[ch][page - 1].get_pixmap(dpi=300, clip=fitz.Rect(*rect))
        im = Image.frombytes('RGB', (pix.width, pix.height), pix.samples)
        trim(im).save(OUT / f'{name}.png', optimize=True)
        print('saved', name)


if __name__ == '__main__':
    import sys
    main(sys.argv[1] if len(sys.argv) > 1 else None)
