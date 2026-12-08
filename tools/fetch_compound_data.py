# -*- coding: utf-8 -*-
"""从公开数据库抓取常见烷烃 / 烯烃 / 环烷烃的物性与谱图峰值数据，
生成 data/compounds.json，供 CLI 与网页的"物性与谱图"功能使用。

用法:
    py -X utf8 tools/fetch_compound_data.py --resolve-only   # 只解析 NIST 编号
    py -X utf8 tools/fetch_compound_data.py --limit 3        # 只抓前 3 个（调试）
    py -X utf8 tools/fetch_compound_data.py                  # 全部抓取并写 JSON
    py -X utf8 tools/fetch_compound_data.py --check          # 校验本地 JSON 的键
    py -X utf8 tools/fetch_compound_data.py --refresh-missing  # 补抓 NIST 字段缺口
    py -X utf8 tools/fetch_compound_data.py --resume         # 从检查点续抓

数据来源与许可（详见生成 JSON 的 meta 字段）:
- NIST Chemistry WebBook (https://webbook.nist.gov):
    沸点 / 熔点 / 临界温度 / 临界压力 / 汽化焓（相变数据页 Mask=4）、
    质谱峰表与红外吸收曲线（JCAMP-DX）。
    NIST 数据为美国政府作品；质谱与红外数据收集（NIST MSDC、Coblentz Society）
    要求引用来源。本项目仅以"峰表 / 降采样曲线 + 来源标注"用于非商业教学演示，
    不重新分发原始谱图文件。
- PubChem (https://pubchem.ncbi.nlm.nih.gov):
    CID、分子量、XLogP、精确质量、IUPAC 名、密度文字值。按 SMILES 查询
    （无歧义），失败再按名称。PubChem 数据为公有领域（public domain）。

清单覆盖: 主清单 41 个精选化合物 + CURATED_EXTRA 补齐 C4H8/C5H10/C6H12/
C7H14/C7H16 的全部构造异构体，共 125 个。NIST 无条目的化合物降级为
仅 PubChem 记录（不跳过）。

注意: 抓取带 0.4 s 节流与重试；全量抓取约需十几分钟。NIST 偶发限流时
个别化合物会暂时抓不到（被降级为仅 PubChem 记录），等抓取跑完后用
``--refresh-missing`` 补一轮即可。
"""

import html
import json
import os
import re
import sys
import time
import urllib.parse
import urllib.request

NIST_BASE = "https://webbook.nist.gov/cgi/cbook.cgi"
PUBCHEM_BASE = "https://pubchem.ncbi.nlm.nih.gov/rest/pug"

UA = "isomer-enumerator/1.0 (course project; contact: student)"
THROTTLE = 0.4
IR_MAX_POINTS = 240

# nist_pick: 名称歧义时按搜索结果条目文本挑选（正则片段），如 r"\(E\)-"
CURATED = [
    # (name_zh, name_en, formula, our_smiles, nist_search_name, fallback_nist_id, nist_pick)
    ('甲烷', 'methane', 'CH4', 'C', 'methane', 'C74828', None),
    ('乙烷', 'ethane', 'C2H6', 'CC', 'ethane', 'C74840', None),
    ('丙烷', 'propane', 'C3H8', 'CCC', 'propane', 'C74986', None),
    ('正丁烷', 'butane', 'C4H10', 'CCCC', 'butane', 'C106978', None),
    ('异丁烷', 'isobutane', 'C4H10', 'CC(C)C', '2-methylpropane', 'C75285', None),
    ('正戊烷', 'pentane', 'C5H12', 'CCCCC', 'pentane', 'C109660', None),
    ('异戊烷', 'isopentane', 'C5H12', 'CC(C)CC', '2-methylbutane', 'C78784', None),
    ('新戊烷', 'neopentane', 'C5H12', 'CC(C)(C)C', '2,2-dimethylpropane', 'C463821', None),
    ('正己烷', 'hexane', 'C6H14', 'CCCCCC', 'hexane', 'C110543', None),
    ('2-甲基戊烷', '2-methylpentane', 'C6H14', 'CC(C)CCC', '2-methylpentane', None, None),
    ('3-甲基戊烷', '3-methylpentane', 'C6H14', 'CCC(C)CC', '3-methylpentane', None, None),
    ('2,2-二甲基丁烷', '2,2-dimethylbutane', 'C6H14', 'CC(C)(C)CC', '2,2-dimethylbutane', None, None),
    ('2,3-二甲基丁烷', '2,3-dimethylbutane', 'C6H14', 'CC(C)C(C)C', '2,3-dimethylbutane', None, None),
    ('正庚烷', 'heptane', 'C7H16', 'CCCCCCC', 'heptane', 'C142825', None),
    ('2-甲基己烷', '2-methylhexane', 'C7H16', 'CC(C)CCCC', '2-methylhexane', None, None),
    ('3-甲基己烷', '3-methylhexane', 'C7H16', 'CCC(C)CCC', '3-methylhexane', None, None),
    ('2,2-二甲基戊烷', '2,2-dimethylpentane', 'C7H16', 'CC(C)(C)CCC', '2,2-dimethylpentane', None, None),
    ('2,3-二甲基戊烷', '2,3-dimethylpentane', 'C7H16', 'CC(C)C(C)CC', '2,3-dimethylpentane', None, None),
    ('2,4-二甲基戊烷', '2,4-dimethylpentane', 'C7H16', 'CC(C)CC(C)C', '2,4-dimethylpentane', None, None),
    ('正辛烷', 'octane', 'C8H18', 'CCCCCCCC', 'octane', 'C111659', None),
    ('正壬烷', 'nonane', 'C9H20', 'CCCCCCCCC', 'nonane', 'C111842', None),
    ('正癸烷', 'decane', 'C10H22', 'CCCCCCCCCC', 'decane', 'C124185', None),
    ('乙烯', 'ethene', 'C2H4', 'C=C', 'ethene', 'C74851', None),
    ('丙烯', 'propene', 'C3H6', 'CC=C', 'propene', 'C115071', None),
    ('1-丁烯', 'but-1-ene', 'C4H8', 'CCC=C', '1-butene', 'C106989', None),
    ('2-丁烯', 'but-2-ene', 'C4H8', 'CC=CC', '2-butene', None, r'\(E\)-'),
    ('异丁烯', '2-methylpropene', 'C4H8', 'CC(C)=C', '2-methylpropene', 'C115114', None),
    ('1-戊烯', 'pent-1-ene', 'C5H10', 'CCCC=C', '1-pentene', 'C109927', None),
    ('2-戊烯', 'pent-2-ene', 'C5H10', 'CCC=CC', '2-pentene', None, r'\(E\)-'),
    ('2-甲基-1-丁烯', '2-methylbut-1-ene', 'C5H10', 'C=C(C)CC', '2-methyl-1-butene', None, None),
    ('2-甲基-2-丁烯', '2-methylbut-2-ene', 'C5H10', 'CC(C)=CC', '2-methyl-2-butene', None, None),
    ('3-甲基-1-丁烯', '3-methylbut-1-ene', 'C5H10', 'CC(C)C=C', '3-methyl-1-butene', None, None),
    ('1-己烯', 'hex-1-ene', 'C6H12', 'CCCCC=C', '1-hexene', 'C592418', None),
    ('环丙烷', 'cyclopropane', 'C3H6', 'C1CC1', 'cyclopropane', 'C75194', None),
    ('环丁烷', 'cyclobutane', 'C4H8', 'C1CCC1', 'cyclobutane', 'C28723', None),
    ('环戊烷', 'cyclopentane', 'C5H10', 'C1CCCC1', 'cyclopentane', 'C28792', None),
    ('环己烷', 'cyclohexane', 'C6H12', 'C1CCCCC1', 'cyclohexane', 'C110827', None),
    ('环庚烷', 'cycloheptane', 'C7H14', 'C1CCCCCC1', 'cycloheptane', None, None),
    ('环辛烷', 'cyclooctane', 'C8H16', 'C1CCCCCCC1', 'cyclooctane', None, None),
    ('甲基环戊烷', 'methylcyclopentane', 'C6H12', 'C1CCCC1(C)', 'methylcyclopentane', None, None),
    ('甲基环己烷', 'methylcyclohexane', 'C7H14', 'C1CCCCC1(C)', 'methylcyclohexane', None, None),
]

# 补齐 C4–C7 分子式的全部构造异构体（键为枚举器输出，见 main() 的自检）。
# 环的 1,2-/1,3-二取代及 1,2,3-三取代取 cis- 条目，烯烃的 E/Z 取 (E)- 条目，
# 与主清单的取舍一致。NIST 无数据时降级为仅 PubChem 记录。
CURATED_EXTRA = [
    ('甲基环丙烷', 'methylcyclopropane', 'C4H8', 'C1CC1(C)', 'methylcyclopropane', None, None),
    ('甲基环丁烷', 'methylcyclobutane', 'C5H10', 'C1CCC1(C)', 'Cyclobutane, methyl-', None, None),
    ('乙基环丙烷', 'ethylcyclopropane', 'C5H10', 'C1CC1(C(C))', 'Cyclopropane, ethyl-', None, None),
    ('1,1-二甲基环丙烷', '1,1-dimethylcyclopropane', 'C5H10', 'C1CC1(C)(C)', 'Cyclopropane, 1,1-dimethyl-', None, None),
    ('1,2-二甲基环丙烷', '1,2-dimethylcyclopropane', 'C5H10', 'C1C(C)C1(C)', 'Cyclopropane, 1,2-dimethyl-', None, r'cis-'),
    ('丙基环丙烷', 'propylcyclopropane', 'C6H12', 'C1CC1(C(C(C)))', 'Cyclopropane, propyl-', None, None),
    ('异丙基环丙烷', 'isopropylcyclopropane', 'C6H12', 'C1CC1(C(C)(C))', 'Cyclopropane, (1-methylethyl)-', None, None),
    ('1-乙基-1-甲基环丙烷', '1-ethyl-1-methylcyclopropane', 'C6H12', 'C1CC1(C)(C(C))', 'Cyclopropane, 1-ethyl-1-methyl-', None, None),
    ('1-乙基-2-甲基环丙烷', '1-ethyl-2-methylcyclopropane', 'C6H12', 'C1C(C)C1(C(C))', 'Cyclopropane, 1-ethyl-2-methyl-, cis-', None, None),
    ('1,1,2-三甲基环丙烷', '1,1,2-trimethylcyclopropane', 'C6H12', 'C1C(C)C1(C)(C)', 'Cyclopropane, 1,1,2-trimethyl-', None, None),
    ('1,2,3-三甲基环丙烷', '1,2,3-trimethylcyclopropane', 'C6H12', 'C1(C)C(C)C1(C)', '1,2,3-trimethylcyclopropane', None, r'c-2,c-3'),
    ('乙基环丁烷', 'ethylcyclobutane', 'C6H12', 'C1CCC1(C(C))', 'Cyclobutane, ethyl-', None, None),
    ('1,1-二甲基环丁烷', '1,1-dimethylcyclobutane', 'C6H12', 'C1CCC1(C)(C)', 'Cyclobutane, 1,1-dimethyl-', None, None),
    ('1,2-二甲基环丁烷', '1,2-dimethylcyclobutane', 'C6H12', 'C1C(C)CC1(C)', 'Cyclobutane, 1,2-dimethyl-, cis-', None, None),
    ('1,3-二甲基环丁烷', '1,3-dimethylcyclobutane', 'C6H12', 'C1CC(C)C1(C)', 'Cyclobutane, 1,3-dimethyl-', None, r'cis-'),
    ('2-己烯', 'hex-2-ene', 'C6H12', 'CCCC=CC', '2-hexene', None, r'\(E\)-'),
    ('3-己烯', 'hex-3-ene', 'C6H12', 'CCC=CCC', '3-hexene', None, r'\(E\)-'),
    ('2-甲基-1-戊烯', '2-methylpent-1-ene', 'C6H12', 'C=C(C)CCC', '1-pentene, 2-methyl-', None, None),
    ('3-甲基-1-戊烯', '3-methylpent-1-ene', 'C6H12', 'CCC(C)C=C', '1-pentene, 3-methyl-', None, None),
    ('4-甲基-1-戊烯', '4-methylpent-1-ene', 'C6H12', 'CC(C)CC=C', '1-pentene, 4-methyl-', None, None),
    ('2-甲基-2-戊烯', '2-methylpent-2-ene', 'C6H12', 'CC(C)=CCC', '2-pentene, 2-methyl-', None, None),
    ('3-甲基-2-戊烯', '3-methylpent-2-ene', 'C6H12', 'CCC(C)=CC', '2-pentene, 3-methyl-', None, r'\(E\)-'),
    ('4-甲基-2-戊烯', '4-methylpent-2-ene', 'C6H12', 'CC(C)C=CC', '2-pentene, 4-methyl-', None, r'\(E\)-'),
    ('2-乙基-1-丁烯', '2-ethylbut-1-ene', 'C6H12', 'CCC(=C)CC', '1-butene, 2-ethyl-', None, None),
    ('2,3-二甲基-1-丁烯', '2,3-dimethylbut-1-ene', 'C6H12', 'CC(C)C(C)=C', '1-butene, 2,3-dimethyl-', None, None),
    ('3,3-二甲基-1-丁烯', '3,3-dimethylbut-1-ene', 'C6H12', 'CC(C)(C)C=C', '1-butene, 3,3-dimethyl-', None, None),
    ('2,3-二甲基-2-丁烯', '2,3-dimethylbut-2-ene', 'C6H12', 'CC(C)=C(C)C', '2-butene, 2,3-dimethyl-', None, None),
    ('2,2,3-三甲基丁烷', '2,2,3-trimethylbutane', 'C7H16', 'CC(C)(C)C(C)C', 'Butane, 2,2,3-trimethyl-', None, None),
    ('3-乙基戊烷', '3-ethylpentane', 'C7H16', 'CCC(C(C))CC', 'Pentane, 3-ethyl-', None, None),
    ('3,3-二甲基戊烷', '3,3-dimethylpentane', 'C7H16', 'CCC(C)(C)CC', 'Pentane, 3,3-dimethyl-', None, None),
    ('1-乙基-2,3-二甲基环丙烷', '1-ethyl-2,3-dimethylcyclopropane', 'C7H14', 'C1(C)C(C)C1(C(C))', 'Cyclopropane, 1-ethyl-2,3-dimethyl-', None, r'cis'),
    ('1,1,2,3-四甲基环丙烷', '1,1,2,3-tetramethylcyclopropane', 'C7H14', 'C1(C)C(C)C1(C)(C)', 'Cyclopropane, 1,1,2,3-tetramethyl-', None, r'cis'),
    ('1,2-二异丙基环丙烷', '1,2-diisopropylcyclopropane', 'C7H14', 'C1C(C(C))C1(C(C))', 'Cyclopropane, 1,2-bis(1-methylethyl)-', None, r'cis'),
    ('1-乙基-2,2-二甲基环丙烷', '1-ethyl-2,2-dimethylcyclopropane', 'C7H14', 'C1C(C)(C)C1(C(C))', 'Cyclopropane, 1-ethyl-2,2-dimethyl-', None, None),
    ('1,1,2,2-四甲基环丙烷', '1,1,2,2-tetramethylcyclopropane', 'C7H14', 'C1C(C)(C)C1(C)(C)', 'Cyclopropane, 1,1,2,2-tetramethyl-', None, None),
    ('1,2,3-三甲基环丁烷', '1,2,3-trimethylcyclobutane', 'C7H14', 'C1C(C)C(C)C1(C)', 'Cyclobutane, 1,2,3-trimethyl-', None, r'cis'),
    ('1-甲基-2-丙基环丙烷', '1-methyl-2-propylcyclopropane', 'C7H14', 'C1C(C)C1(C(C(C)))', 'Cyclopropane, 1-methyl-2-propyl-, cis-', None, r'1-methyl-2-propylcyclopropane'),
    ('1-异丙基-2-甲基环丙烷', '1-isopropyl-2-methylcyclopropane', 'C7H14', 'C1C(C)C1(C(C)(C))', 'Cyclopropane, 1-methyl-2-(1-methylethyl)-', None, r'cis-'),
    ('1-乙基-1,2-二甲基环丙烷', '1-ethyl-1,2-dimethylcyclopropane', 'C7H14', 'C1C(C)C1(C)(C(C))', 'Cyclopropane, 1-ethyl-1,2-dimethyl-', None, r'cis-'),
    ('1-乙基-3-甲基环丁烷', '1-ethyl-3-methylcyclobutane', 'C7H14', 'C1C(C)CC1(C(C))', 'Cyclobutane, 1-ethyl-3-methyl-', None, r'cis-'),
    ('1,1,2-三甲基环丁烷', '1,1,2-trimethylcyclobutane', 'C7H14', 'C1C(C)CC1(C)(C)', 'Cyclobutane, 1,1,2-trimethyl-', None, None),
    ('1-乙基-2-甲基环丁烷', '1-ethyl-2-methylcyclobutane', 'C7H14', 'C1CC(C)C1(C(C))', 'Cyclobutane, 1-ethyl-2-methyl-', None, r'cis-'),
    ('1,1,3-三甲基环丁烷', '1,1,3-trimethylcyclobutane', 'C7H14', 'C1CC(C)C1(C)(C)', 'Cyclobutane, 1,1,3-trimethyl-', None, None),
    ('1,3-二甲基环戊烷', '1,3-dimethylcyclopentane', 'C7H14', 'C1CC(C)CC1(C)', 'Cyclopentane, 1,3-dimethyl-', None, r'cis-'),
    ('正丁基环丙烷', 'butylcyclopropane', 'C7H14', 'C1CC1(C(C(C(C))))', 'Cyclopropane, butyl-', None, None),
    ('异丁基环丙烷', 'isobutylcyclopropane', 'C7H14', 'C1CC1(C(C(C)(C)))', 'Cyclopropane, (2-methylpropyl)-', None, None),
    ('仲丁基环丙烷', 'sec-butylcyclopropane', 'C7H14', 'C1CC1(C(C)(C(C)))', 'sec-butylcyclopropane', None, None),
    ('叔丁基环丙烷', 'tert-butylcyclopropane', 'C7H14', 'C1CC1(C(C)(C)(C))', 'Cyclopropane, (1,1-dimethylethyl)-', None, None),
    ('1,1-二乙基环丙烷', '1,1-diethylcyclopropane', 'C7H14', 'C1CC1(C(C))(C(C))', 'Cyclopropane, 1,1-diethyl-', None, None),
    ('1-甲基-1-丙基环丙烷', '1-methyl-1-propylcyclopropane', 'C7H14', 'C1CC1(C)(C(C(C)))', 'Cyclopropane, 1-methyl-1-propyl-', None, None),
    ('1-异丙基-1-甲基环丙烷', '1-isopropyl-1-methylcyclopropane', 'C7H14', 'C1CC1(C)(C(C)(C))', 'Cyclopropane, 1-methyl-1-(1-methylethyl)-', None, None),
    ('1,2-二甲基环戊烷', '1,2-dimethylcyclopentane', 'C7H14', 'C1CCC(C)C1(C)', 'Cyclopentane, 1,2-dimethyl-, cis-', None, None),
    ('丙基环丁烷', 'propylcyclobutane', 'C7H14', 'C1CCC1(C(C(C)))', 'Cyclobutane, propyl-', None, None),
    ('异丙基环丁烷', 'isopropylcyclobutane', 'C7H14', 'C1CCC1(C(C)(C))', 'isopropylcyclobutane', None, None),
    ('1-乙基-1-甲基环丁烷', '1-ethyl-1-methylcyclobutane', 'C7H14', 'C1CCC1(C)(C(C))', 'Cyclobutane, 1-ethyl-1-methyl-', None, None),
    ('乙基环戊烷', 'ethylcyclopentane', 'C7H14', 'C1CCCC1(C(C))', 'Cyclopentane, ethyl-', None, None),
    ('1,1-二甲基环戊烷', '1,1-dimethylcyclopentane', 'C7H14', 'C1CCCC1(C)(C)', 'Cyclopentane, 1,1-dimethyl-', None, None),
    ('1-庚烯', 'hept-1-ene', 'C7H14', 'CCCCCC=C', '1-heptene', None, None),
    ('2-庚烯', 'hept-2-ene', 'C7H14', 'CCCCC=CC', '2-heptene', None, r'\(E\)-'),
    ('3-庚烯', 'hept-3-ene', 'C7H14', 'CCCC=CCC', '3-heptene', None, r'\(E\)-'),
    ('2-甲基-1-己烯', '2-methylhex-1-ene', 'C7H14', 'C=C(C)CCCC', '1-hexene, 2-methyl-', None, None),
    ('3-甲基-1-己烯', '3-methylhex-1-ene', 'C7H14', 'C=CC(C)CCC', '1-hexene, 3-methyl-', None, None),
    ('4-甲基-1-己烯', '4-methylhex-1-ene', 'C7H14', 'CCC(C)CC=C', '1-hexene, 4-methyl-', None, None),
    ('5-甲基-1-己烯', '5-methylhex-1-ene', 'C7H14', 'CC(C)CCC=C', '1-hexene, 5-methyl-', None, None),
    ('2-甲基-2-己烯', '2-methylhex-2-ene', 'C7H14', 'CC(C)=CCCC', '2-hexene, 2-methyl-', None, None),
    ('3-甲基-2-己烯', '3-methylhex-2-ene', 'C7H14', 'CC=C(C)CCC', '2-hexene, 3-methyl-', None, r'\(E\)-'),
    ('4-甲基-2-己烯', '4-methylhex-2-ene', 'C7H14', 'CCC(C)C=CC', '2-hexene, 4-methyl-', None, r'\(E\)-'),
    ('5-甲基-2-己烯', '5-methylhex-2-ene', 'C7H14', 'CC(C)CC=CC', '2-hexene, 5-methyl-', None, r'\(E\)-'),
    ('2-甲基-3-己烯', '2-methylhex-3-ene', 'C7H14', 'CC(C)C=CCC', '3-hexene, 2-methyl-', None, r'\(E\)-'),
    ('3-甲基-3-己烯', '3-methylhex-3-ene', 'C7H14', 'CCC(C)=CCC', '3-hexene, 3-methyl-', None, r'\(E\)-'),
    ('2-乙基-1-戊烯', '2-ethylpent-1-ene', 'C7H14', 'CCC(=C)CCC', '1-pentene, 2-ethyl-', None, None),
    ('3-乙基-1-戊烯', '3-ethylpent-1-ene', 'C7H14', 'CCC(C(C))C=C', '1-pentene, 3-ethyl-', None, None),
    ('3-乙基-2-戊烯', '3-ethylpent-2-ene', 'C7H14', 'CCC(C(C))=CC', '2-pentene, 3-ethyl-', None, None),
    ('2,3-二甲基-1-戊烯', '2,3-dimethylpent-1-ene', 'C7H14', 'C=C(C)C(C)CC', '1-pentene, 2,3-dimethyl-', None, None),
    ('3,4-二甲基-1-戊烯', '3,4-dimethylpent-1-ene', 'C7H14', 'CC(C)C(C)C=C', '1-pentene, 3,4-dimethyl-', None, None),
    ('3,3-二甲基-1-戊烯', '3,3-dimethylpent-1-ene', 'C7H14', 'CCC(C)(C)C=C', '1-pentene, 3,3-dimethyl-', None, None),
    ('2,4-二甲基-1-戊烯', '2,4-dimethylpent-1-ene', 'C7H14', 'CC(C)CC(C)=C', '1-pentene, 2,4-dimethyl-', None, None),
    ('4,4-二甲基-1-戊烯', '4,4-dimethylpent-1-ene', 'C7H14', 'CC(C)(C)CC=C', '1-pentene, 4,4-dimethyl-', None, None),
    ('2,3-二甲基-2-戊烯', '2,3-dimethylpent-2-ene', 'C7H14', 'CC(C)=C(C)CC', '2-pentene, 2,3-dimethyl-', None, None),
    ('3,4-二甲基-2-戊烯', '3,4-dimethylpent-2-ene', 'C7H14', 'CC(C)C(C)=CC', '2-pentene, 3,4-dimethyl-', None, r'\(E\)-'),
    ('2,4-二甲基-2-戊烯', '2,4-dimethylpent-2-ene', 'C7H14', 'CC(C)C=C(C)C', '2-pentene, 2,4-dimethyl-', None, None),
    ('4,4-二甲基-2-戊烯', '4,4-dimethylpent-2-ene', 'C7H14', 'CC(C)(C)C=CC', '2-pentene, 4,4-dimethyl-', None, r'\(E\)-'),
    ('2,3,3-三甲基-1-丁烯', '2,3,3-trimethylbut-1-ene', 'C7H14', 'CC(C)(C)C(C)=C', '1-butene, 2,3,3-trimethyl-', None, None),
    ('2-乙基-3-甲基-1-丁烯', '2-ethyl-3-methylbut-1-ene', 'C7H14', 'CC(C)C(=C)CC', '1-butene, 2-ethyl-3-methyl-', None, None),
]

_last_request = [0.0]


def _throttle():
    wait = THROTTLE - (time.time() - _last_request[0])
    if wait > 0:
        time.sleep(wait)
    _last_request[0] = time.time()


def http_get(url, retries=3):
    for attempt in range(retries + 1):
        _throttle()
        req = urllib.request.Request(url, headers={"User-Agent": UA})
        try:
            with urllib.request.urlopen(req, timeout=30) as resp:
                return resp.read().decode("utf-8", "replace")
        except Exception as exc:  # noqa: BLE001 —— 网络故障统一重试
            if attempt == retries:
                return None
            time.sleep(1.5 * (attempt + 1))
    return None


def strip_tags(text):
    return html.unescape(re.sub(r"<[^>]+>", "", text)).strip()


def resolve_nist_id(name, fallback, pick=None):
    """通过 NIST 名称搜索解析物种编号，返回 (nist_id, 条目标题)。

    NIST 搜索页有两种形态: 精确命中时直接渲染该物种页面（带 Mask= 数据段
    链接），歧义时先列出候选条目。因此优先取 Mask= 数据段链接里的 ID；
    若给定了 pick 正则，则改在候选条目里按条目标题挑选。标题用于人工
    核验是否命中正确的物种（尤其同名异构体）。
    """
    url = NIST_BASE + "?" + urllib.parse.urlencode({"Name": name, "Units": "SI"})
    page = http_get(url)
    if not page:
        return fallback, None
    if pick:
        m = re.search(
            r"ID=(C\d+)&amp;Units=SI\">([^<]*" + pick + r"[^<]*)</a>", page,
            re.I)
        if m:
            return m.group(1), strip_tags(m.group(2))
        return fallback, None
    m = re.search(r"ID=(C\d+)&amp;Units=SI&amp;Mask=\d", page)
    if m:
        title = re.search(r"<title>(.*?)</title>", page, re.S)
        return m.group(1), strip_tags(title.group(1)) if title else None
    m = re.search(r"ID=(C\d+)&amp;Units=SI\">([^<]*)</a>", page)
    if m:
        return m.group(1), strip_tags(m.group(2))
    return fallback, None


def fetch_phase(nist_id):
    """解析相变数据页的 Tboil / Tfus / Ttriple / Tc / Pc / ΔvapH 行。

    Tfus 的 AVG 有时被离群测量值污染（如异丁烷 140 ± 100 K，文献三相点
    其实是 113.55 K），此时回退到第一个 Ttriple 实验行并在 quantity 里
    标注，保证展示出来的熔点有意义。
    """
    page = http_get(
        NIST_BASE + "?" + urllib.parse.urlencode(
            {"ID": nist_id, "Units": "SI", "Mask": "4"})
    )
    if not page:
        return {}
    rows = {}
    for chunk in re.split(r'<tr class="', page)[1:]:
        cls = chunk[:3]
        cells = [strip_tags(c) for c in re.findall(r"<td[^>]*>(.*?)</td>", chunk, re.S)]
        if len(cells) < 3 or cells[0] not in ("Tboil", "Tfus", "Ttriple", "Tc", "Pc"):
            continue
        m = re.match(r"([\d.]+)\s*(?:&plusmn;|\u00b1)?\s*([\d.]*)", cells[1])
        if not m:
            continue
        entry = {
            "quantity": cells[0],
            "value_K": float(m.group(1)),
            "uncertainty": (m.group(2).rstrip(".") or None) if m.group(2) else None,
            "method": "AVG" if cls == "cal" else (cells[4] if len(cells) > 4 else None),
            "source": "NIST WebBook phase change data",
        }
        if cells[0] == "Pc" and len(cells) > 2:
            entry["unit"] = cells[2]
        rows.setdefault(cells[0], []).append(entry)
    out = {}
    for key in ("Tboil", "Tfus"):
        group = rows.get(key)
        if not group:
            continue
        pick = next((e for e in group if e["method"] == "AVG"), group[0])
        if key == "Tfus":
            try:
                uncertainty = float(pick.get("uncertainty") or 0)
            except ValueError:
                uncertainty = 0.0
            triple = rows.get("Ttriple")
            if uncertainty >= 5.0 and triple:
                pick = triple[0]
        out[key] = pick
    for key in ("Tc", "Pc"):
        group = rows.get(key)
        if not group:
            continue
        pick = next((e for e in group if e["method"] == "AVG"), group[0])
        if key == "Pc":
            pick = _normalize_pressure(pick)
        out[key] = pick
    vap = _parse_vaporization_enthalpy(page, out.get("Tboil"))
    if vap:
        out["DHvap"] = vap
    return out


def _normalize_pressure(entry):
    """把相变页的 Pc 统一成 MPa。NIST 表格单位列可能写 bar/kPa/atm。"""
    unit = (entry.get("unit") or "").lower()
    factor = {"mpa": 1.0, "bar": 0.1, "kpa": 0.001, "atm": 0.101325}.get(unit, 1.0)
    if unit not in ("mpa", "bar", "kpa", "atm"):
        return entry
    normalized = dict(entry)
    normalized["value_mpa"] = round(entry["value_K"] * factor, 4)
    normalized["unit"] = "MPa"
    return normalized


def _parse_vaporization_enthalpy(page, tboil_entry):
    """解析独立表格 Enthalpy of vaporization；优先取最接近沸点温度的行。"""
    marker = page.find("Enthalpy of vaporization")
    if marker < 0:
        return None
    segment = page[marker:marker + 12000]
    entries = []
    for chunk in re.split(r'<tr class="', segment)[1:]:
        cls = chunk[:3]
        cells = [strip_tags(c) for c in re.findall(r"<td[^>]*>(.*?)</td>", chunk, re.S)]
        if len(cells) < 2:
            continue
        m = re.match(r"([\d.]+)\s*(?:&plusmn;|\u00b1)?\s*([\d.]*)", cells[0])
        t = re.match(r"([\d.]+)", cells[1])
        if not (m and t):
            continue
        entries.append({
            "quantity": "DHvap",
            "value_kj_mol": float(m.group(1)),
            "uncertainty": (m.group(2).rstrip(".") or None) if m.group(2) else None,
            "temperature_K": float(t.group(1)),
            "method": "AVG" if cls == "cal" else (cells[2] if len(cells) > 2 else None),
            "source": "NIST WebBook phase change data",
        })
    if not entries:
        return None
    tboil = None
    if tboil_entry:
        try:
            tboil = float(tboil_entry["value_K"])
        except (TypeError, ValueError):
            tboil = None
    if tboil is not None:
        return min(entries, key=lambda e: abs(e["temperature_K"] - tboil))
    return entries[0]


def fetch_ms(nist_id):
    """解析质谱 JCAMP 的 PEAK TABLE。"""
    url = NIST_BASE + "?" + urllib.parse.urlencode(
        {"JCAMP": nist_id, "Index": "0", "Type": "Mass"})
    text = http_get(url)
    if not text:
        return None
    header, cas, molform = {}, None, None
    body_lines = []
    for line in text.splitlines():
        line = line.strip()
        if line.startswith("##"):
            if "=" in line:
                key, _, value = line[2:].partition("=")
                header[key.strip()] = value.strip()
            continue
        body_lines.append(line)
    cas = header.get("CAS REGISTRY NO")
    molform = header.get("MOLFORM")
    pairs = re.findall(r"(\d+)\s*,\s*(\d+)", " ".join(body_lines))
    if not pairs:
        return None
    peaks = [[int(mz), int(rel)] for mz, rel in pairs]
    return {
        "peaks": peaks,
        "source": "NIST WebBook mass spectrum (electron ionization)",
        "nist_ms_no": header.get("$NIST MASS SPEC NO"),
        "cas": cas,
        "molform": molform,
    }


def fetch_ir(nist_id):
    """从 Mask=80 页面取第一个 IR-SPEC 链接，抓 JCAMP 曲线并降采样。"""
    page = http_get(
        NIST_BASE + "?" + urllib.parse.urlencode(
            {"ID": nist_id, "Units": "SI", "Mask": "80"})
    )
    if not page:
        return None
    links = re.findall(
        r'href="/cgi/cbook\.cgi\?ID=\w+&amp;(?:Units=SI&amp;)?Type=IR-SPEC&amp;Index=(\d+)[^"]*"[^>]*>(.*?)</a>',
        page, re.S)
    if links:
        index, title = links[0]
        title = strip_tags(title)
    else:
        # 只有一张谱时页面没有 IR-SPEC 列表，直接给 JCAMP 下载链接
        direct = re.findall(
            r'href="/cgi/cbook\.cgi\?JCAMP=%s&amp;Index=(\d+)&amp;Type=IR[^"]*"[^>]*>(.*?)</a>'
            % re.escape(nist_id), page, re.S)
        if not direct:
            return None
        index, raw_title = direct[0]
        title = strip_tags(raw_title) or "IR Spectrum"
    url = NIST_BASE + "?" + urllib.parse.urlencode(
        {"JCAMP": nist_id, "Index": index, "Type": "IR"})
    text = http_get(url)
    if not text:
        return None
    header = {}
    curves = []
    for line in text.splitlines():
        line = line.strip()
        if line.startswith("##"):
            if "=" in line:
                key, _, value = line[2:].partition("=")
                header[key.strip()] = value.strip()
        elif re.match(r"^[\d.]+(?:\s+-?\d+(?:\.\d+)?)+$", line):
            tokens = line.split()
            try:
                x = float(tokens[0])
            except ValueError:
                continue
            curves.append([x] + [float(t) for t in tokens[1:]])
    yfactor = float(header.get("YFACTOR", "1"))
    delta = float(header.get("DELTAX", "1"))
    points = []
    for row in curves:
        x0 = row[0]
        for i, y_raw in enumerate(row[1:]):
            points.append((round(x0 + i * delta, 3), round(y_raw * yfactor, 5)))
    if len(points) < 4:
        return None
    step = max(1, len(points) // IR_MAX_POINTS)
    sampled = points[::step]
    if sampled[-1] != points[-1]:
        sampled.append(points[-1])
    return {
        "points": [list(p) for p in sampled],
        "source": "NIST WebBook IR spectrum (JCAMP-DX, downsampled)",
        "title": title,
    }


def fetch_pubchem(smiles=None, name=None):
    """PubChem 基础物性: 优先按 SMILES 查询（无歧义），失败再按名称。

    取 CID、分子量、XLogP、精确质量、IUPAC 名；再经 PUG-View 取密度文字。
    失败时返回 {}。
    """
    fields = "IUPACName,XLogP,ExactMass,MolecularFormula,MolecularWeight"
    cid = None
    props = []
    for query in (("smiles/" + urllib.parse.quote(smiles)) if smiles else None,
                  ("name/" + urllib.parse.quote(name)) if name else None):
        if not query:
            continue
        url = PUBCHEM_BASE + "/compound/" + query + "/property/" + fields + "/JSON"
        try:
            text = http_get(url)
            data = json.loads(text) if text else None
        except ValueError:
            data = None
        if data:
            props = data.get("PropertyTable", {}).get("Properties", [])
            if props:
                cid = props[0].get("CID")
                break
    out = {}
    if props:
        p = props[0]
        out["pubchem_cid"] = p.get("CID")
        if p.get("MolecularWeight") is not None:
            out["molecular_weight"] = p["MolecularWeight"]
        if p.get("XLogP") is not None:
            out["xlogp"] = p["XLogP"]
        if p.get("ExactMass") is not None:
            out["exact_mass"] = p["ExactMass"]
        if p.get("IUPACName"):
            out["iupac_name"] = p["IUPACName"]
    if cid:
        view = http_get(PUBCHEM_BASE + "/pug_view/data/compound/%s/JSON?heading=Density" % cid)
        if view:
            try:
                density = _first_density_string(json.loads(view))
            except ValueError:
                density = None
            if density:
                out["density"] = {
                    "text": density,
                    "source": "PubChem (public domain)",
                }
    return out


def _first_density_string(data):
    def walk(sec):
        for s in sec:
            if s.get("TOCHeading") == "Density" and "Information" in s:
                for info in s["Information"]:
                    v = info.get("Value", {})
                    strings = v.get("StringWithMarkup") or v.get("String") or []
                    for item in strings:
                        text = item.get("String", item) if isinstance(item, dict) else item
                        if re.search(r"g/cu cm|g/cm|kg/m|g/L|g/ml", str(text)):
                            return str(text)
            if "Section" in s:
                found = walk(s["Section"])
                if found:
                    return found
        return None

    return walk(data.get("Record", {}).get("Section", []))


def load_enumeration_keys(formula):
    """本项目枚举器对该分子式产出的全部 SMILES（用作数据键）。"""
    sys.path.insert(0, "src")
    from isomer.enumerate import enumerate_isomers
    from isomer.smiles import to_smiles

    return {to_smiles(iso.skeleton) for iso in enumerate_isomers(formula).all()}


def main(argv):
    if "--check" in argv:
        return check_existing()

    if "--refresh-ir" in argv:
        return refresh_missing_ir()

    if "--refresh-phase" in argv:
        return refresh_phase()

    if "--refresh-missing" in argv:
        return refresh_missing()

    sys.path.insert(0, "src")
    entries = CURATED + CURATED_EXTRA
    limit = None
    for i, arg in enumerate(argv):
        if arg == "--limit" and i + 1 < len(argv):
            limit = int(argv[i + 1])
    if limit:
        entries = entries[:limit]

    if "--resolve-only" in argv:
        ok = 0
        for name_zh, name_en, formula, smiles, nist_name, fallback, pick in entries:
            nist_id, title = resolve_nist_id(nist_name, fallback, pick)
            print("%-14s %-34s -> %s%s" % (
                name_zh, nist_name, nist_id or "无",
                "  [%s]" % title if title else ""))
            if nist_id:
                ok += 1
        print("解析成功 %d/%d" % (ok, len(entries)))
        return 0

    # 自检: 每个 SMILES 键必须能被本项目枚举器产出
    keys_by_formula = {}
    for name_zh, name_en, formula, smiles, nist_name, fallback, pick in entries:
        keys = keys_by_formula.setdefault(formula, load_enumeration_keys(formula))
        if smiles not in keys:
            print("ERROR: %s 的 SMILES 键 %s 不在 %s 的枚举结果中" % (name_zh, smiles, formula))
            return 1

    compounds = {}
    resume_path = "data/compounds.partial.json"
    if "--resume" in argv and os.path.isfile(resume_path):
        compounds = json.load(open(resume_path, encoding="utf-8"))
        print("从 %s 恢复，已完成 %d 个化合物（已抓取的键跳过）"
              % (resume_path, len(compounds)), flush=True)
    for idx, (name_zh, name_en, formula, smiles, nist_name, fallback, pick) in enumerate(entries, 1):
        if smiles in compounds:
            print("[%3d/%3d] %s (%s) ... 已抓取，跳过"
                  % (idx, len(entries), name_zh, smiles), flush=True)
            continue
        print("[%3d/%3d] %s (%s) ..." % (idx, len(entries), name_zh, smiles), flush=True)
        nist_id, nist_title = resolve_nist_id(nist_name, fallback, pick)
        record = {
            "name_en": name_en,
            "name_zh": name_zh,
            "formula": formula,
        }
        if nist_id:
            record["nist_id"] = nist_id
            print("          NIST %s  [%s]" % (nist_id, nist_title or "?"), flush=True)
            phase = fetch_phase(nist_id)
            if "Tboil" in phase:
                record["boiling_point"] = phase["Tboil"]
            if "Tfus" in phase:
                record["melting_point"] = phase["Tfus"]
            if "Tc" in phase:
                record["critical_temperature"] = phase["Tc"]
            if "Pc" in phase:
                record["critical_pressure"] = phase["Pc"]
            if "DHvap" in phase:
                record["vaporization_enthalpy"] = phase["DHvap"]
            ms = fetch_ms(nist_id)
            if ms:
                record["ms"] = ms
                if not record.get("boiling_point") and ms.get("cas"):
                    record["cas"] = ms["cas"]
                record.setdefault("cas", ms.get("cas"))
            ir = fetch_ir(nist_id)
            if ir:
                record["ir"] = ir
            if not any(key in record for key in (
                    "boiling_point", "melting_point", "critical_temperature",
                    "critical_pressure", "vaporization_enthalpy",
                    "ms", "ir", "cas")):
                # 桩页面: 物种存在但无任何数据段，不算有效 NIST 条目
                del record["nist_id"]
                print("          NIST 条目无数据，仅取 PubChem 字段", flush=True)
            print("          bp=%s mp=%s Tc=%s Pc=%s DHvap=%s ms=%s ir=%s" % (
                record.get("boiling_point", {}).get("value_K", "-"),
                record.get("melting_point", {}).get("value_K", "-"),
                record.get("critical_temperature", {}).get("value_K", "-"),
                record.get("critical_pressure", {}).get("value_mpa", "-"),
                record.get("vaporization_enthalpy", {}).get("value_kj_mol", "-"),
                "%dpeaks" % len(record["ms"]["peaks"]) if "ms" in record else "-",
                "%dpts" % len(record["ir"]["points"]) if "ir" in record else "-",
            ), flush=True)
        else:
            print("          NIST 无条目，仅取 PubChem 字段", flush=True)
        record.update(fetch_pubchem(smiles=smiles, name=name_en))
        if not record.get("pubchem_cid"):
            print("          WARNING: PubChem 也未命中", flush=True)
        compounds[smiles] = record
        if idx % 5 == 0:
            with open(resume_path, "w", encoding="utf-8") as handle:
                json.dump(compounds, handle, ensure_ascii=False)
            print("          [检查点：%d 个已写入 %s]"
                  % (len(compounds), resume_path), flush=True)

def build_notes(compounds):
    """根据当前记录集生成 meta.notes（供全量抓取与补抓后共用）。"""
    missing_nist = [r["name_en"] for r in compounds.values() if "nist_id" not in r]
    missing_ir = [r["name_en"] for r in compounds.values()
                  if "nist_id" in r and "ir" not in r]
    notes = [
        "化合物的键是本项目枚举器输出的 SMILES；每个键都经过"
        " enumerate_isomers(分子式) 结果集的校验。",
        "含 E/Z 异构的烯烃（如 2-丁烯）取 (E)-构型的 NIST 数据，"
        "环上 1,2-/1,3-二取代及 1,2,3-三取代取 cis- 构型的 NIST 数据，"
        "因为本枚举器只区分构造异构体。",
        "临界压力统一换算为 MPa（NIST 表格单位列可能写 bar/kPa/atm）；"
        "汽化焓取自 NIST 相变页的独立 Enthalpy of vaporization 表，"
        "优先取温度最接近沸点的实验行。",
        "红外曲线经均匀降采样至最多 %d 个点，分辨率信息见 title。" % IR_MAX_POINTS,
    ]
    if missing_nist:
        notes.append(
            "以下化合物在 NIST WebBook 无可用条目（或名称未解析），"
            "仅含 PubChem 物性：%s。" % "、".join(sorted(missing_nist)))
    if missing_ir:
        notes.append(
            "以下化合物在 NIST 页面无红外谱或谱图无下载链接（第三方授权限制），"
            "故不含红外数据：%s。" % "、".join(missing_ir))
    return notes


    notes = build_notes(compounds)
    payload = {
        "meta": {
            "generated_by": "tools/fetch_compound_data.py",
            "generated_on": time.strftime("%Y-%m-%d"),
            "compound_count": len(compounds),
            "sources": {
                "NIST Chemistry WebBook": {
                    "url": "https://webbook.nist.gov",
                    "what": ("沸点 / 熔点 / 临界温度 / 临界压力 / 汽化焓（相变数据页）、"
                             "质谱峰表、红外吸收曲线（降采样）"),
                    "license": ("NIST 数据为美国政府作品；质谱（NIST MSDC）与红外（Coblentz "
                                "Society 等）收集要求引用来源，部分谱图带第三方授权限制。"
                                "本项目仅以峰表 / 降采样曲线 + 来源标注用于非商业教学演示。"),
                },
                "PubChem": {
                    "url": "https://pubchem.ncbi.nlm.nih.gov",
                    "what": "CID、分子量、XLogP、精确质量、IUPAC 名、密度文字值",
                    "license": "公有领域（public domain）",
                },
            },
            "notes": notes,
        },
        "compounds": compounds,
    }
    out_path = "data/compounds.json"
    os.makedirs(os.path.dirname(out_path), exist_ok=True)
    with open(out_path, "w", encoding="utf-8") as handle:
        json.dump(payload, handle, ensure_ascii=False, indent=2)
        handle.write("\n")
    print("完成: %d 个化合物写入 %s" % (len(compounds), out_path))
    if os.path.isfile(resume_path):
        os.remove(resume_path)
    return 0


def refresh_phase():
    """重抓全部记录的相变数据（含 Tc/Pc/ΔvapH 与 Tfus→Ttriple 回退），其余字段不动。"""
    out_path = "data/compounds.json"
    data = json.load(open(out_path, encoding="utf-8"))
    compounds = data["compounds"]
    changed = 0
    for smiles, record in compounds.items():
        if "nist_id" not in record:
            continue
        phase = fetch_phase(record["nist_id"])
        for key, quantity in (("boiling_point", "Tboil"), ("melting_point", "Tfus"),
                              ("critical_temperature", "Tc"), ("critical_pressure", "Pc"),
                              ("vaporization_enthalpy", "DHvap")):
            if quantity in phase:
                record[key] = phase[quantity]
                changed += 1
        print("  %s (%s) bp=%s mp=%s%s" % (
            smiles, record.get("name_en"),
            record.get("boiling_point", {}).get("value_K", "-"),
            record.get("melting_point", {}).get("value_K", "-"),
            " [三相点]" if record.get("melting_point", {}).get("quantity") == "Ttriple"
            else ""), flush=True)
    with open(out_path, "w", encoding="utf-8") as handle:
        json.dump(data, handle, ensure_ascii=False, indent=2)
        handle.write("\n")
    print("相变数据刷新完成（%d 个字段更新）" % changed)
    return 0


def refresh_missing_ir():
    """只给现有 JSON 里缺红外的记录补抓 IR，其余字段不动。"""
    out_path = "data/compounds.json"
    data = json.load(open(out_path, encoding="utf-8"))
    compounds = data["compounds"]
    todo = [(s, r) for s, r in compounds.items() if "ir" not in r]
    print("缺红外的记录: %d 个" % len(todo), flush=True)
    got = 0
    for smiles, record in todo:
        ir = fetch_ir(record["nist_id"])
        if ir:
            record["ir"] = ir
            got += 1
            print("  %s (%s) ir=%dpts" % (smiles, record.get("name_en"),
                                          len(ir["points"])), flush=True)
        else:
            print("  %s (%s) 仍无红外（页面无下载链接）" % (smiles, record.get("name_en")),
                  flush=True)
    with open(out_path, "w", encoding="utf-8") as handle:
        json.dump(data, handle, ensure_ascii=False, indent=2)
        handle.write("\n")
    print("补抓完成: %d/%d 个拿到红外" % (got, len(todo)))
    return 0


NIST_KEYS = ("boiling_point", "melting_point", "critical_temperature",
             "critical_pressure", "vaporization_enthalpy", "ms", "ir")


def refresh_missing():
    """给现有 JSON 里 NIST 字段有缺口的记录补抓（只填缺口，不覆盖已有值）。

    抓取过程中 NIST 偶发限流/失败会导致个别化合物被误判为"条目无数据"
    而降级成仅 PubChem 记录；本命令对剩余缺口整体扫两轮，尽量跨过
    限流窗口。每次重抓 10 条就回写一次 JSON，中断后可反复重跑。
    """
    out_path = "data/compounds.json"
    data = json.load(open(out_path, encoding="utf-8"))
    compounds = data["compounds"]
    entries_by_smiles = {
        smiles: (nist_name, fallback, pick)
        for _zh, _en, _formula, smiles, nist_name, fallback, pick
        in CURATED + CURATED_EXTRA
    }
    filled = 0
    for sweep in (1, 2):
        todo = [
            (smiles, record)
            for smiles, record in compounds.items()
            if ("nist_id" not in record
                or not record.get("pubchem_cid")
                or any(key not in record for key in NIST_KEYS))
        ]
        if not todo:
            break
        print("第 %d 轮补抓: %d 条" % (sweep, len(todo)), flush=True)
        for idx, (smiles, record) in enumerate(todo, 1):
            nist_name, fallback, pick = entries_by_smiles.get(
                smiles, (record.get("name_en"), None, None))
            gaps_before = ("nist_id" not in record) + (not record.get("pubchem_cid")) + sum(
                key not in record for key in NIST_KEYS)
            nist_id = record.get("nist_id")
            if not nist_id:
                nist_id, _title = resolve_nist_id(nist_name, fallback, pick)
            if nist_id:
                phase = fetch_phase(nist_id)
                for key, quantity in (("boiling_point", "Tboil"),
                                      ("melting_point", "Tfus"),
                                      ("critical_temperature", "Tc"),
                                      ("critical_pressure", "Pc"),
                                      ("vaporization_enthalpy", "DHvap")):
                    if key not in record and quantity in phase:
                        record[key] = phase[quantity]
                if "ms" not in record:
                    ms = fetch_ms(nist_id)
                    if ms:
                        record["ms"] = ms
                        record.setdefault("cas", ms.get("cas"))
                if "ir" not in record:
                    ir = fetch_ir(nist_id)
                    if ir:
                        record["ir"] = ir
                if not any(key in record for key in NIST_KEYS) and "cas" not in record:
                    # 仍是桩页面（物种存在但无数据段），与主流程一致地不留 nist_id
                    record.pop("nist_id", None)
                    print("  [%2d/%d] %s (%s) 仍为桩页面" % (
                        idx, len(todo), smiles, record.get("name_en")), flush=True)
                else:
                    record["nist_id"] = nist_id
            else:
                print("  [%2d/%d] %s (%s) 仍无 NIST 条目" % (
                    idx, len(todo), smiles, record.get("name_en")), flush=True)
            if not record.get("pubchem_cid"):
                pub = fetch_pubchem(smiles=smiles, name=record.get("name_en"))
                if pub:
                    record.update(pub)
            missing = [k for k in NIST_KEYS if k not in record]
            if not record.get("pubchem_cid"):
                missing.append("pubchem")
            if "nist_id" not in record:
                missing.append("nist_id")
            gaps_after = len(missing)
            if gaps_after < gaps_before:
                filled += 1
            print("  [%2d/%d] %s (%s) 缺:%s" % (
                idx, len(todo), smiles, record.get("name_en"),
                ",".join(missing) or "已补齐"), flush=True)
            if idx % 10 == 0:
                with open(out_path, "w", encoding="utf-8") as handle:
                    json.dump(data, handle, ensure_ascii=False, indent=2)
                    handle.write("\n")
                print("          [检查点：已处理 %d 条并回写]" % idx, flush=True)
    meta = data.setdefault("meta", {})
    meta["notes"] = build_notes(compounds)
    meta["compound_count"] = len(compounds)
    meta["generated_on"] = time.strftime("%Y-%m-%d")
    with open(out_path, "w", encoding="utf-8") as handle:
        json.dump(data, handle, ensure_ascii=False, indent=2)
        handle.write("\n")
    print("补抓完成: %d 个字段缺口被补齐" % filled)
    return 0


def check_existing():
    sys.path.insert(0, "src")
    data = json.load(open("data/compounds.json", encoding="utf-8"))
    compounds = data["compounds"]
    problems = []
    warnings = []
    for smiles, record in compounds.items():
        keys = load_enumeration_keys(record["formula"])
        if smiles not in keys:
            problems.append(smiles)
        if "nist_id" not in record and "pubchem_cid" not in record:
            problems.append(smiles + " (NIST 与 PubChem 都无数据)")
        if "nist_id" in record and "ms" not in record:
            warnings.append(smiles + " (无质谱)")
        if "nist_id" in record and "ir" not in record:
            warnings.append(smiles + " (无红外，页面无下载链接)")
    print("共 %d 个化合物" % len(compounds))
    if warnings:
        print("警告条目:")
        for item in warnings:
            print("  -", item)
    if problems:
        print("问题条目:")
        for item in problems:
            print("  -", item)
        return 1
    print("全部 SMILES 键与枚举结果一致，且每条记录都有 NIST 或 PubChem 数据。")
    return 0


if __name__ == "__main__":
    sys.exit(main(sys.argv[1:]))
