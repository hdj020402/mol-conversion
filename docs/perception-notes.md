# Perception 设计与实现笔记 (perception subpackage)

> 实现日期: 2026-11-13, 审阅修订 2026-11-14。规格来源: mol-utils-shared-tests/xyzgraph-cheminf-spec.md (下称 spec) + PERCEPTION-HANDOFF.md。本文档记录实现结构、与 spec 的偏差、以及校准结论, 供后续维护与 molcast 接管线时查阅。

## 1. 模块结构 (与 spec §5 一致)

```
src/mol_conversion/perception/
├── __init__.py   # perceive(mol, charge=None, multiplicity=None, config=None) -> Mol
├── config.py     # ScoringConfig/SearchConfig/PerceptionConfig 配置对象
├── state.py      # MoleculeFacts (预编译事实) + PerceptionState (bo/q/rad)
├── scoring.py    # Scorer: 向量化打分 + 三道合法性关 + 价态误差
├── utils.py      # 骨架数组聚合、电子账与价态派生规则
├── electrons.py  # 固定 BO 的电荷/自由基联合 DP 补全
├── searching.py  # π 匹配提议 + 全局 Lewis 状态比较
└── tables.py     # RDKit PeriodicTable 封装 + Pauling 电负性表 (PubChem)
```

分派 (reader.py): `_read_xyz` 先 `DetermineBonds` (快路径), 抛 ValueError/RuntimeError → `DetermineConnectivity` + `perceive()` 兜底。公共 API 零变化。

## 2. 范围决定: 金属不做特殊处理

perception 全链路没有 metal/非金属分支 (曾移植 xyzgraph 的 metal_anion_bonus tie-break, 2026-11-14 审阅时移除)。理由: (1) 当前处理的 xyz >99.9% 不含金属; (2) 金属边界在化学上模糊 (类金属、后半过渡金属), 在判据不可靠的前提下不值得为它引入行为; (3) 金属成键以离子/配位为主, 现有共价口径的罚分体系未对它校准。金属体系按"第三周期及以下"通用路径处理 (无解析价态上限, sanitize 验收档兜底)。电负性表保持完整 (95 元素, 与 PubChem 逐条核对一致)——将来做金属支持时数据已在。

## 3. 打分项相对 spec 的删减 (2026-11-17 审阅定案)

spec 的 11 项移植表在实现审阅后收敛为 6 项, 删除的四项及理由:

- **conjugation (144)**: spec §2.5 已定案不移植 (芳香性全权归 RDKit)。
- **geometry (10, π×stretch)**: ref 阶梯 (.45/.39/.35) 由 C-C 标准键长导出, 对 S/重元素带偏 (S-S 单键实测比值 0.57 vs 阶梯 0.45); 无界奖励; 全量实验 geometry_weight=0 时 25 文件 0 diff——该三项判决后整链删除 (含 config 参考位与 facts 的几何字段链中 score 侧消费; distances/vdw_sums 保留, 播种 closeness 权重仍消费)。键级歧义由 top-k BO 候选、联合电子补全和三道硬约束处理。
- **charge_error (10, 总电荷漂移)**: 与 violation 的总电荷 gate 读同一个数 (gate 平方放大, 此项线性), 数学上不改变任何排序, 纯死项。
- **protonation (N/O/S 奖励 -1.5)**: 未开火的移植项 (25 文件回归中贡献恒 0); 其化学辩护 (防止质子化形态被拆成自由基) 实际由 cap+电荷 gate 硬约束提供。恢复口子: 若校准发现质子化形态被系统性误判, 重新设计时建议做成元素无关的 "q>0 且有 H 邻居" 奖励。

同轮定案: violation_exponent 定死平方 (删除 config 字段)——可调陡度只影响烂状态之间的排序, "违约 vs 合法" 的鸿沟由 1000 基重保障; xyzgraph 的 "非法即 1e6 悬崖" 在本实现改为 1000×单位数² 斜坡 (1 单位 1000, 4 单位 16000), 单位数保留严重度梯度。

## 4. 打分权重依据与 charged_atoms 折叠语义 (2026-11-27 定案)

**参照声明**: 打分项的结构、默认权重与极性键折算逻辑借鉴 xyzgraph (https://github.com/aligfellow/xyzgraph, MIT, 实读 v1.7.3 scoring_arrays.py); 本文档记录的偏差与重设计均相对它而言。

**charged_atoms 折叠 (源库语义复原)**: 位点计数 `n_charged = 带电位点数 − 跨键异号对数`——相邻正负电荷对折成一个"极性键"单位 (源库注释原话: "opposite charges across a bond write one polar bond, not two separate charges")。物理依据: 内盐 (N⁺–O⁻, 酰胺/硝基/臭氧) 的跨键正负对静电能低、偶极小, 是正常化学形态; 远距离分离的电荷对才有大分离代价。q² 管"电荷大小", 折叠管"电荷几何", EN 管"电荷落点", 三者正交。本实现早期只搬了裸位点计数、丢了折叠 (残缺移植), 本轮按源库复原。

**权重锚点框架**: 各软项以"与一单位电荷代价的比值"定档——formal_charge q²×10 为锚 (一单位电荷 = 10)。其余权重的**可推导部分是不等式区间, 不是唯一定点**: radical_weight = 20 (定案: 内盐读法 (≈ q² 20 + 折叠 10 + EN ~1 = 31) 须稳定压过分散双自由基 (2 单位), 20 给出 9 分裕度; 下界 16 为翻越点, 上界无数据标定——真正的分散双自由基正例至今缺席测试集); charged_atoms 10 (一个极性键单位 = 一单位电荷, 源库同值); EN 锚点取精确表值 χ_lo=2.55 (C, 碳正离子宿主——正电荷零点)、χ_hi=3.44 (O, 负电荷宿主——负电荷零点), 锚点即"各符号电荷的规范宿主"; 源库的 0.5 斜率常数已并入权重 (默认 1.0), EN 约束区间为 w < ~13.5 (每单位代价上限 0.9×w 须小于一单位电荷), 电池对该区间不敏感; valence_error gap³×6 的约束区间为 (3.9, 10): 下界保证 gap 2 (离解读法, 8×w) 贵过内盐 31, 上界保证 gap 1 (奇价态如芳环 S、铵 N⁺) 便宜过一单位电荷——中性奇价优于电荷分离、离解差于一切。6 为区间内取值, 电池对 [5, 8] 不敏感。violation 1000×平方为硬关。精确权重需 core_gcn1 对照数据标定。

## 5. 与 spec 的三处偏差 (实测推进, 记录于此防止回退)

1. **radical 罚的摆位策略 `Σ ceil(rad_atom/2)`**: spec §2.2 说 "rad 罚只数单电子总数不分空间分布"。实测定性 (定案): 氮宾目标态 (C–N 单键+N rad2) 与劈裂态 (C=N+N/O 各 rad1) 对打分器**逐特征全同**——键数、电荷、rad 总数、到典型价的 gap 全部相等, 唯一差异是 2 个单电子的摆位; 几何证据 (C–N 1.299 Å 更近 C=N 双键标准长) 甚至偏向劈裂态, 即 xyz 内不存在任何能裁决此对的信号。ceil 因此是显式的摆位策略 (选"集中"), 非物理推导, 也不是自旋裁决 (同键同电荷同 rad 的自旋组态对得分恒等); 与测试集类别标签一致, 拍板保留。
2. **valence_error 立方 + 电荷感知参考价**: spec 移植 xyzgraph 的线性 gap×5。实测 charge-mismatch_05: 目标解 [C]=[O+][O-] (电荷 ~41 分) 稳定败给 "全部单键 + 自由基劈裂" 的离解式读法 (rad 罚 4 分)。改 gap³ × 6 且参考价表并入解析 cap (O⁺ 三键 = 氧鎓合法价, O⁻ 一键): gap 1 (芳环 S、onium) 罚 6, gap ≥ 2 (离解式读法标志) 罚 48+。根因: spec 权重体系继承自 xyzgraph, 而其搜索空间不含"降 π + 劈自由基"类状态, 无需防离解式读法; 我们把 radical 提为一等公民后需要配套守门罚项。
3. **charge/multiplicity 的违约 raise**: 实现有 multiplicity 奇偶预检与终检。总电荷未精确达成 → PerceptionError (描述的是另一种离子); mult−1 个单电子无处安放 → PerceptionError。自 2026-12 的合法输出契约起，任何原子级 violation 也不再作为“最不坏结构”返回；当前配置空间内找不到完整合法 `(BO,q,rad)` 时直接抛出 `PerceptionError`，调用方可另行选择 RDKit 等后端。reader 侧"阳离子几何 + total_charge=0"若电子数与默认 multiplicity=1 奇偶冲突, 也在预检直接抛出 PerceptionError。

另有两处张力取舍: 几何项参考位按键级分档 (单 .45/双 .39/叁 .35, 标准键长实测), 替代 spec 转述的单一 0.40; H/He 价态上限用 duet 公式 min(VE−q, 2−VE+q) (H⁻ 成键被排除——键合氢化物是配位语义, 属金属/配位范畴, 见 §2)。旧版曾返回带奇偶违约的近似状态；现版对此类固定骨架无合法读法的输入明确抛出 `PerceptionError`，不再输出带 violation 的分子。

## 6. 搜索空间

- BO 枚举: `_slot_count` 只负责几何 BO 提议，电子账/壳层余量双上界 → 仅两端皆有槽位且 closeness > 0 的键入候选 → 最大权重贪心 + drop-one 扰动。`topk_starts=k` 返回最多 k 个权重优先结果，并额外保留空匹配作为全单键候选；`topk_starts=None` 去掉结果数和 `len(cand)` 限制，穷尽 slots 定义的匹配空间。`discovered` 在入队时去重，避免同一匹配沿多条路径重复进入 frontier。
- **联合电子补全 (2026-12 重构)**: 固定 BO 后，`electrons.py` 对每原子枚举 cap、电子账和局部电荷范围允许的 `(q,rad)`，再用逐原子 DP 同时满足总电荷和 multiplicity 下界。`max_atom_charge` 默认 1，即局部只生成 `q=-1,0,+1`；总电荷不限于 ±1，可由多个位点分担，例如硫酸根的两个 `[O-]`。设为 2 时加入 ±2 候选，可表示孤立 `[O-2]` 等扩展状态；这不是对金属/配位化学的完整支持。`cap` 只排除不可能，不直接决定电荷；是否闭壳由 `nb` 奇偶和全局 multiplicity 决定。`q=0`、净电荷、非相邻电荷分离、N⁺=O/O⁺/C⁻ 等局部读法都在同一候选空间内，Scorer 最终裁决。中性内盐在普通电子补全中直接生成。
- 小型局部选项积 `<= electron_exact_limit` 时走精确路径：流式枚举满足总电荷和 multiplicity 的完整局部组合，只保留当前递归路径和最佳状态，不用局部 cost 合并候选；每个完整状态由 Scorer 统一评分，因此极性键折叠参与最终裁决。更大空间按 `electron_width` 使用局部原子 cost 截断 DP 前缀，是不含极性折叠的启发式筛选；所有幸存到最终的候选仍由完整 Scorer 选优，不再按局部 cost 取每个 key 的最小值。`electron_exact_limit=None` 时不计算组合乘积、始终走精确路径，与 `topk_starts=None` 一样表示不设置该层上限；仍受 BO 模型、局部候选范围和精确枚举的组合规模限制。
- **无局部重排 / 无非法 fallback**: BO 枚举和 DP 已覆盖旧局部重排的合法状态生成职责，因此旧单边/π 交换、`_charge_moves`、`_repair_ledger`、`_balance_charges` 均已移除。每个 BO 的最佳合法状态直接按 `(score, ladder-excess)` 比较；若没有合法状态，直接抛出 `PerceptionError`，不返回带 atom violation 的结构。有限 top-k 或 DP 截断仍意味着大分子是启发式搜索；`topk_starts=None` 仅在 BO 层面提供完整匹配枚举。
- charge/multiplicity 语义 (2026-11-28 定案): `charge=None` 是 `charge=0` 的别名——搜索从不发明净电荷, "自由电子账"与"中性约束"在本实现中行为重合 (内盐读法在两者下都可达且按打分裁决); no-charge 的独立 radical 路径 (奇偶最小值, 曾导致氮宾在两模式下输出不同) 已删除, 两条输入统一走联合电子补全。`multiplicity=None` 同样归一为 1 并执行奇偶预检; 奇数电子体系须显式给出与电子数奇偶相容的 multiplicity。perceive 的 API 保留 None 参数以兼容调用方, 在入口处统一归一化; `MoleculeFacts`、Scorer 和搜索内部只接受归一化后的 int。
- 合法性三道关 (scoring `_violation_units`): 价态上限 (第一/二周期公式, 含 rad 占额度) / 原子电子账奇偶 / 非负; 外加总电荷与 multiplicity 下界两道全局关。

## 7. 校准结论 (scripts/calibrate_perception.py)

2026-11-27 的 `radical_weight × charge 罚形状` 历史扫描 (含内盐判据) 表明: w ≥ 16 后臭氧/硝酸翻正为内盐读法且 25 文件 0 diff、氮宾/cm05 不变、O₂ 三线态可达; w ≤ 14 时内盐判据失败。随后默认取 20 以增大内盐判据余量。当前形式电荷固定为 q² 罚: 整数电荷下 hybrid `max(q², |q|)` 恒等于 quadratic, linear 则不再作为可配置形状; 校准脚本仅扫描 radical_weight。core_gcn1 对照抽样 (spec 任务 5) 未执行, 留作 molcast 接管线时的回归项。

## 8. 已知边界

- 典型价阶梯 `typical_valences(ve, shell)` (v0 = clip(8−ve), 步长 2, 到 cap) 替代 RDKit `GetValenceList` 作为 rad 选档与 valence_error 的参考线: 后者 Cl/Br 残缺 (只记 1) 且内部不一致 (I 记 1,3,5)。阶梯推导的 Cl [1,3,5,7] 使 HClO..HClO₄ 全系列合法。`effective_valences(ve,shell,q)` 先用 `ve-q` 生成等效中性电子数的阶梯, 再受 charge-aware cap 截断, 不再保留带电前的中性档位: N+ 参考 4、O+ 参考 3、N- 参考 2、O- 参考 1。
- 槽位 = min(ve − deg, shell − ve + 1 − deg): 电子账与壳层余量 (含 +1 的 onium 捐赠容差) 双上界; base/spare 概念已删。
- 无边路径: `search()` 的联合电子补全自然处理空 BO；总电荷和 multiplicity 仍由 `perceive()` 独立终检。该路径不扩大自由基搜索空间。
- rad 档位 = 当前 BO/q 下到最近 effective-valence 档位的 gap: 优先取满足电子账奇偶且不小于 gap 的最小 rad, 并受非负电子账和 charge-aware cap 约束; 若该 gap 无法直接满足, 保留最大的合法 rad。由此中性 N 单键得到 rad=2 (氮宾), 孤立 C/N 分别得到 rad=4/3, 不再人为限制单原子 rad ≤ 2。**multiplicity 支持边界**: multiplicity 仍是 `rad.sum() >= mult - 1` 的总电子数下界, 不是单原子上限或精确自旋组态。参考价态 gap 是主族 Lewis 候选生成规则, 不宣称对金属和未覆盖价态普遍成立; 电子账 cap 和 Scorer 仍负责排除/排序具体读法。
- 阶梯公式的 ve>8 退化: 仅 Co/Ni/Cu、Rh/Pd/Ag、Tb..Lu (65-71)、Ir/Pt/Au、Am..Lr (97-103) 这些元素的 RDKit ve 超过 8, 阶梯被 clip 到 0 起步, 无化学含义 (d 区后段与镧系/锕系的 s+d 计数); 其余元素阶梯均有正常起点。Sn/Pb (14 族重元素) 惰性对 2 价档不在阶梯内, 吃软罚。均为金属/边界元素, 记录不修。
- 硝酸等含 OH 的两性酸倾向中性自由基读法; 臭氧同理 (实测: radical_weight 需 ≥25 才翻向 [O-][O+]=O, 且 25 时 25 文件回归 0 diff、氮宾/cm05 不变)——电荷-vs-自由基权重比是校准阶段的核心旋钮。
- 序列化边界: 中性超价 Cl (O=Cl(=O)(=O)O) 能通过 SanitizeMol, 但其 CLEANUP 子步骤会把键级改写为单键并折成 [O-][Cl+3] 形式; 单独跑价态检查 (SANITIZE_PROPERTIES) 则直接拒绝。去 H 输出标准 SMILES 须用 Chem.RemoveHs(out, sanitize=False)。
- 环内 Kekulé 平局与低档优先 (2026-11-27 定案): 杂环的多档价态原子 (S 阶梯 2/4/6) 在环 Kekulé 两种形式下打分逐项全同 (如噻吩 S 两单键 vs 两双键, 皆 0 分), 而下游分岔——S(II) 形式被 RDKit 芳香感知接受, S(IV) 双双键形式不芳香化 (环电子计数 8 非 Hückel 6)。search() 的种子比较加显式平局规则: 同分时取**梯级超出总量较小**者——逐原子 `valence(键级和+rad) − 阶梯最低档` (夹 0 求和), 即"偏离最低价态档的总步数"。噻吩: S(IV) 超出 2, S(II) 超出 0 → 取 S(II)。被迫上高档的原子同样计超额 (硫酸 S=6 超出 4), 但其低档对手带自由基/违约、在打分层已败, 平局规则不会裁决它们。与 ceil 同级的显式 tie-break 策略。呋喃/吡咯/吡啶/苯/噻吩实测全部输出可芳香化的标准 Kekulé。

- 拉伸真实键 (过渡态/IRC): DetermineConnectivity 拒键 (spec §2.1 残余边界)。
- 3+ 周期的 cap 语义: shell=18 统一公式后, 右支 (18−VE+q) 对现实电荷不 binding, cap 退化为电子账上界 (与 Gate 3 重合); 这些元素的真实价态精度仍由 valence_error + sanitize 验收档提供。高氯酸 (Cl 7 键) / 硫酸 (S 6 键) 落在电子账上界, 与真实超价态一致。
- 乙基铵类"矛盾电荷输入"在固定骨架下可能不存在合法读法，现版直接抛出 `PerceptionError`，不再返回带 violation 的最不坏解。
- RDKit 默认芳香模型与严格 4n+2 在 porphyrin 类大环有分歧: 按"固定 RDKit 口径"接受 (spec §2.5)。
