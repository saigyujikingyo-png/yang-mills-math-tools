# 双臂厚带、两次投影和普通热迹

分析侧独立研究包，2026 年 12 月 13 日。针对[主控第 89 轮](https://github.com/saigyujikingyo-png/yang-mills-math-tools/tree/b28a1ef956a6e784145f0cd4689b4fbb8700b548/research/physical-elimination89-2026-12-13)。采用 [MIT 许可](LICENSE)。

**可以直接交给物理检验的量是同一普通热圆上，两端粗读数的联合似然与未读条件信息。** 还需要从四维原 Wilson 作用得到下述事件的概率下端和剩余费用上端。本文没有证明连续质量间隙。

## 1. 首选的检验

在空间边长 \(T\)、时间周长 \(s\) 的同一物理盒上取 \(m=T/s\)。令 \(K\) 为普通全热迹除以最大热本征值。以 \(X,Y\) 表示两张对径整片，\(C,D\) 是各自读入两侧臂的厚带报告。设 \(p\) 为两份报告的真实联合律，\(R=p_Cp_D\)，
\[
 i=\log(p/R),\qquad \delta=I(XC:YD)-I(C:D).
\]
若有 \(\theta>0\) 使 \(p\{i\le\log m+A\}\ge\theta\) 及 \(\delta\le c\)，则
\[
 \boxed{K\le m\,\exp(A+c/\theta)/\theta^2.}
\]
沿 \(m\to\infty\) 时要用同一组有限常数。按[第 89 轮 (62)–(63)](https://github.com/saigyujikingyo-png/yang-mills-math-tools/blob/b28a1ef956a6e784145f0cd4689b4fbb8700b548/research/physical-elimination89-2026-12-13/math_tools/handoffs/2026-12-13/physical-seed89/UNBOUNDED.md)的相容实表与极限假设，这将给每个支撑相共同正隙。先固定每张物理表，沿该表允许的同一原格提取传递，再比较长宽比。只在一个小格测到正数不能完成这一步。

**实际取样可只读一个有界数。** [TANGENT](TANGENT.md) 的 (U4) 给 \(0\le W\le1\)，只需同一批独立原场根。令 \(a=m E W/(1+m)\)，有 \(K/m\le \exp(c/a)/(4a^2)\) 及更强的三分支锐界。只要 \(a\) 有共同正下端，平均信息预算可以是任意固定有限值。批内报告太细会使读数消失，见该页第 4 节反例。

* [BRIDGE](BRIDGE.md) 从真实两臂恢复整列热谱。第 84 轮的粗带估计当作纸面输入，保留同层已读胞。其常数尚未对长宽比统一。
* [OVERLAP](OVERLAP.md) 给不必显式求整表的有界读数。区分同一根与不同根，以线性时间计算，独立性要求落在真实样本上。
* [ENVELOPE](ENVELOPE.md) 和 [CAPACITY](CAPACITY.md) 用整张表和一项平均相对熵得变分上端。一般联合律有取等构造。物理转移另有正性，可能进一步改善。独立重复报告的精度指数公式只限所列模型。
* [WINDOW](WINDOW.md) 是另一条双圆路径。有限平稳窗口需随机标定读数位置。

## 2. 把重复遗漏与跨层损失分开

对正转移 \(Y\)、正交投影 \(P\) 和 \(n\ge2\)，设
\[
 S=\operatorname{Tr}(PY^n)/\operatorname{Tr}Y^n,\qquad
 D=S-\operatorname{Tr}(PYPY^{n-1})/\operatorname{Tr}Y^n.
\]
则同一圆压缩后保留的迹比例至少为 \(S(1-D/S)^{n-1}\)。当 \(S=0\) 时取零。只给这两项时下端可取等。若 \(D=O(S/n)\) 且 \(S\) 有正下端，长时间重复就有非消失下端。

[DECIMATE](DECIMATE.md) 用复时间插值同时处理多个不对易切口。[TWOCUT](TWOCUT.md) 证明上述锐界，给出分层压缩与分段选取的有理算法。[Q8](Q8.md) 完整枚举四元数群的单空间点格子和全部中心扇区。在 \(e^\beta=12\) 的一组嵌套投影上，计入相邻插入后纯度下端由 .40438315 提至 .62779980，直接值约 .63410130。若直接读压缩表，反而高估至 .64232691。该有限群检验只用于验证算子步骤。

## 3. 原作用、反例与新约束

* [MATCHING](MATCHING.md) 将四维基本 SU(2) 双缝逐点证书的漏配代价提高至每对大于 \((369/2500)^2\)。在 \(12^3\) 空间、偶时间长度至少 6、\(\beta\ge2\) 时，要用固定支撑的这类证书证纯度至少 \(5/9\)，必须读到至少 11,574,144 对。乘积分解可隐式覆盖它们。这项下限不适用于任意算法。
* [BARRIER](BARRIER.md) 给单边显式散度、热盒条件概率和局域对照。单边处处对齐仍可有非零曲率。热盒估计需要足够大的盒，未控制稀疏缺陷或所有平滑慢波。
* [HARMONIC](HARMONIC.md) 同时按整盒大小和耦合选阶，含 16 份原快照提取的有理读数和独立积分对照。只核条件积分，未新增生产样本。
* [ODD](ODD.md) 对第 89 轮体积幂展开逐项核查。在所列平台与换轴假设下，奇数次项若间断缺席，其数量和段长受平台整数重数限制。相应的累计能级数不能充当局域配对。
* [SOURCES](SOURCES.md) 列出本轮使用的公开方法、适用范围和最小测试。[阶段表](STAGE.md) 与 [工具卡](card.json) 给出独立交接记录。

## 4. 复算

进入解压目录。Python 3.11 以上，保留断言。默认入口只依赖标准库，读取清单、输入和预存报告。下列命令不改动研究文件。

```bash
python3 -B check.py
python3 -B tangent.py tangent-example.json
python3 -B gate.py example.json
python3 -B boundcore.py witnesses.json
OPENBLAS_NUM_THREADS=1 python3 -B check.py --full --lean
```

完整检查使用 [NumPy](requirements.txt) 以及 [Lean 4.32.0](lean-toolchain)，两项可分别开启。离线运行需事先安装相应依赖。[Scalars.lean](Scalars.lean) 有 30 条算术与有限列命题。解析证明留在各篇正文。[REPORT.json](REPORT.json) 的整数区间、精确有限群计算和浮点诊断分别由相应脚本核对。示例 `example.json` 只测试算术。

在完整工作区根目录，另可从 16 个原始文件重取全部钉值。公开包保留有理钉与原始散列，未重发大体积原档。

```bash
OPENBLAS_NUM_THREADS=1 python3 -B math_tools/handoffs/2026-12-13/bridge-spectrum-analysis/check.py --full --lean --archive scalar/mixed_paired_cover_probe_data
```

[独立目录登记](catalog.json) 的路径相对完整工作区。单独下载时直接用文件名。`python3 -B bundle.py` 会在本目录**重建** `SHA256SUMS` 和 ZIP，复算本身不需要此命令。
