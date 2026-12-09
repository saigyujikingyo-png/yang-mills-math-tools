# ETD38｜完整物理低能源、局部 Gram 响应与空间压缩边界

**2026-12-09 · PROVED-DRAFT · 四维物理质量间隙 OPEN**

[中文主报告](../ETD38-PHYSICAL-COMPRESSION-SIGNED-TRANSPORT.md) 给出主要结论、证明逻辑和应用边界。本目录保留起始工作编号 ETD37；并发 ETD37 先到后，本轮公开编号改为 ETD38，触发记录和执行历史不重写。

## 本轮完成了什么

本轮把三个此前未付价的对象变成明确的数学接口：完整物理非真空范数的真实有符号正测度表示；所有真实低能物理源上的局部空间曲率指数尾界；源依赖私有链接时的冗余 Gram 逆矩与混合导数控制。另有完整连续小图上的空间压缩定理及反例，保留原始磁作用和无限表示尾部。

全部解析结论仍为证明草稿。局部短流没有完成中心符号改变；空间小图没有增长体积的一致误差；完整四维有符号谱收缩尚未取得。

| 研究链 | 证明入口 | 新返回的范围 |
|---|---|---|
| R1–R5 | [实际物理交换](root/PHYSICAL-EXCHANGE.md)、[Abelian 负环](root/ABELIAN-EXCHANGE-SIGN.md)、[有质量匹配锁定](root/MATCHING-LOCK-MASSIVE.md)、[物理局部交换](root/GAUSS-PARTIAL-SWAP.md)、[磁对易子](root/MAGNETIC-SWAP-COMMUTATOR.md) | 中性及电扇区完整准入；真实典型律与局部 Gauss/磁动力学的控制反例 |
| SD1–SD5 | [完整源动力学](source_dynamics/README.md) | 真实波函数 Sobolev、局部 Haar 熵、窗口指数磁矩、实际 Perron 比率、选定块联合尾界 |
| SN1–SN5 | [实际归一化源与 Gram 短流](signed_neutral/README.md) | 真空归一化源梯度、物理 Fisher、全窗口逆 Gram、混合导数、带实际 Jacobian 的平滑短流 |
| SC2–SC6 | [空间压缩](spatial_compression/README.md) | 相交切割障碍、嵌套切割修复、相对交叉余项、完整小图谱极限、低荷截断丢失真实 Perron 权重 |

## 实际计数与验证记录

[EVENT-LEDGER.json](EVENT-LEDGER.json) 保留 **21 次实际障碍—检索—返回过程，严格去重后 20 项新返回**：R5 + SD5 + SN5 + SC5。SC1 与晚到 ETD37 的实际边界荷预算重合，计零；SC4 的荷跃迁规则、SC5 的已有图分解也不另计。SC6 是去重之后针对真实相交磁接口新触发并检索证明的再攻击，未把检查补成研究事件。这个计数不代表二十项文献首创定理或二十次外部模型调用。

- [冻结重跑](REPLAY.json) 与 [验证范围](CHECK-RECORD.md)
- [同团队交叉冷读](REVIEW.md)
- [原始文献读取入口](SOURCE-INDEX.md) 与 [三家公开证明材料刷新](SOURCE-REFRESH.md)
- [并发去重](CONCURRENT-INTEGRATION.md) 与 [精确剩余输入](OPEN-INPUTS.md)
- [逐文件 SHA256](SHA256SUMS)

四个程序可分别运行，也可执行 `python replay_checks.py`，后者将冻结脚本复制到不同临时目录再执行，保留输出和脚本前后哈希。程序依赖 Python 3、NumPy、SciPy、SymPy、mpmath；具体版本保留在结果中。不需要联网下载数据，也没有完整四维 Gibbs 抽样。复现所需的完整源代码就在本包中，浮点诊断不升级成区间证明。

SC1 及其检查保留为有出处的零计数重构，便于复核。来自上一轮的检查没有混入本轮执行总数；主报告及本包外的并发文件均保持原样。

## 后续准入合同

下一伴随主攻为 **P1-PHYSICAL-WINDOW-SIGNED-LOCAL-TRANSPORT**。完整原始 Wilson 物理转移、真实共同边际、所有源干涉、中性激发和电扇区、固定正物理时间必须同时保留。目标是把实际传输后的有符号源矩阵与已付价的物理窗口二次型连接，并取得有效相位改变或完整有符号收缩。

原有 P1-ACTUAL-TRANSPORTED-POSTERIOR-SOURCE-GRAM、P1-PHYSICAL-THERMAL-SIGNED-RESIDUAL 和 P1-ACTUAL-BOUNDARY-CHARGE-BLOCK-GLUING 均继续开放。有限盒子的物理谱控制之后，空间延伸、正确极限次序和连续源/真空重构仍须单独证明。
