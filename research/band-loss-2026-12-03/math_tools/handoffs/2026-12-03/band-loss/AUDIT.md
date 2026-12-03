# 第十五轮核读与来源筛选

* [forward-rank 固定稿](https://github.com/saigyujikingyo-png/yang-mills-math-tools/blob/771b8b5971d4165ffa76baf90e54ea922ef63ccb/research/forward-rank-2026-12-03/math_tools/handoffs/2026-12-03/forward-rank/README.md)及[原包](https://raw.githubusercontent.com/saigyujikingyo-png/yang-mills-math-tools/771b8b5971d4165ffa76baf90e54ea922ef63ccb/research/forward-rank-2026-12-03/wilson-forward-rank-2026-12-03.zip)，193 项，SHA256 `3892fa39c77e91e7e22be039e6ce076601619eda854e42e74f744b3a57139cea`。
* [forward-loss 固定稿](https://github.com/saigyujikingyo-png/yang-mills-math-tools/blob/97df46e2bedefa53a495c715aa19fecf0d012c6f/research/forward-loss-2026-12-03/math_tools/handoffs/2026-12-03/forward-loss/README.md)及[原包](https://raw.githubusercontent.com/saigyujikingyo-png/yang-mills-math-tools/97df46e2bedefa53a495c715aa19fecf0d012c6f/research/forward-loss-2026-12-03/wilson-forward-loss-2026-12-03.zip)，23 项，SHA256 `95a5412db4147ca0f691c7f176ca50983c844a6d0e89f4546f0b9468b4268410`。

两包路径合并后保留 197 个原输入，见[逐项散列](inputs.sha256)。原包自带清单、根说明等不当作研究输入。已分别从固定版下载核对，在独立目录重跑主程序、三份附录、21 条上游 Lean 算术和时间收缩补证。另按原程序各盒重放首尾各两链，四盒共 16 链。第 265 阶段旧单弦工作上端仍约为所需 20.91 倍。新增的两盒全链重放与这次抽查有重叠。

## 对原稿三个关节的检查

**完整圆的权。** [CIRCLE 第 2 节](../forward-rank/CIRCLE.md)中，固定 \(X=X_0,Y=X_1,A=X_M\)。以 X 作起点，负臂的 \(h_A=m(X)T^M(X,A)\) 与正臂余项 \(h'_A=m(Y)T^{M-1}(Y,A)\) 之间是归一一步电核。两端规范平均允许在一边吸收切口的时间键。\(M\ge2\) 保证正臂余项仍带投影。给定 X、A 后，负臂局域换权恰好移除 X 上的整份磁权中涉及目标边的部分和前一步四个电因子。先积目标边后得到删面核，先积负臂后得到 \(w_A\)。归一化只用 \(Ew_A\)。\(j=M\) 在 A 上直接读，\(j=0\) 的共边项先用相邻字符分解。其余横差项不共边。关于磁面的最坏成本为 \(4\cdot4-3=13\) 张，连电面与标量分母得 \(e^{38\beta}\)。

[二态精确对照](kernel.py)保留整条原路径。三种核 \(1+a xy\) 配 \(m(-1)=1,m(1)=2\)，偶周期 4、6、8，全部九例逐项复出含 A 的条件比和 j 从 1 到 M 的删边恒等式。若改为给定 A 再各自归一，两条权虽都均值 1，九例在 A 上均出错。四层、\(a=1/2\) 时差为 \(116640000/19523745241\)。该对照只检查条件次序。

**时间倾斜。** [forward-loss 第 2 节](../forward-loss/README.md)在真空用 \(d\nu=(1-x)d\mu\)，故
\[
 D=\nu_0\int (r-x)^2(1-x)\,d\mu\ge
 \nu_0\|(I-P)(r-P)f\|^2,\qquad r=\nu_1/\nu_0 .
\]
逆矩与 \(\nu_0\ge\gamma\) 确实给 \(r\ge1/2870\)。选阶改常数为 3600 后 \(6.5^4<1800,\ 22^4>10800\)，两个导数均正，最小端移到 \(G(6,22)\)。余量在 \(1/2881\) 仍超过 \(1/2000\)。[VOLUME 式 (12)](../forward-rank/VOLUME.md)用逆乘积的负幂凸性，不需强加 \(d/K\ge1\)。热圆存在 \(x>1\)，不能沿用真空倾斜的正性。这个失败由[BAND 第 4 节](BAND.md)单独复现。

**合并时空表。** 先并集去重再乘入 \(1-x^h\)，把同次幂边界收齐。每个空间位置的并表矩阵为路径关联矩阵的直和，\(E^*E\) 的路径块主对角 2、次对角 −1，没有周期首尾粘合。固定 K 时最小特征值下端 \(4\sin^2(\pi/(2K+2))\)。[程序](kernel.json)逐一核验 1020 张整数表的分解与有理下端 \(4/(K+1)^2\)。上游推导保留全部法向位置及时间交叉时成立。位置数与时间数一起增长必须另证相对估计。加入[带频率限制的整条法向表](MOMENTUM.md)后仍有时间合并的代价。

## 本轮外部输入

运行 `python3 -B math_tools/tool.py feeds`，48 小时缓存的输出 SHA256 `2ae20b349b1bd4c8c0f7f8e4a836d9c0d113ab916c050684265a2a155b05ebbd`，与前轮一致。另读原文条目。下面分别列出可迁移步骤和所需的独立检查。

* [Lüscher 的正转移构造](https://bib-pubdb1.desy.de/record/396349?ln=en)支持在同一个普通格上换 x 方向作时间。这里另需保留切口的规范投影和完整时间周长。第 (2) 式为交叉谱，不能由正转移推成全正系数。
* [Lüscher 与 Weisz 的多层估计](https://arxiv.org/pdf/hep-lat/0108014#page=13)给固定切片的条件更新法。五、六步读数需在不同开段相乘，同段的随机均值平方一般有偏。
* [NIST DLMF `18.5](https://dlmf.nist.gov/18.5)及[递推公式](https://dlmf.nist.gov/18.9)给第四类与第一类 Chebyshev 的三角表示。本文独立做全矩阵的等号构造和固定物理宽度的增长率。最低阶核验 \(R=3,q=1/3,r=3/4\) 可直接查出 \(1/81\)。
* [arXiv:2611.24374](https://arxiv.org/abs/2611.24374)将欧氏相关量的正谱线性泛函与数据相容区间结合。可借用其区分统计与函数近似误差的思路。这里另行给系数绝对和及按原整链合成的区间，未由有限前缀推断无限尾。
* [arXiv:2612.00849](https://arxiv.org/abs/2612.00849)采用固定两个紧方向格数及非平凡磁通量，消去紧方向零模。可对照本轮 \(\sigma_0\) 的作用。普通周期近零模式没有因该文而得到下端。[arXiv:2612.00046](https://arxiv.org/abs/2612.00046)讨论问题表述和解题策略，不作为本稿动力学输入。
* 跟踪 [OpenAI 公开数学仓](https://github.com/openai/math/blob/3344da59991ed94f9ba711217b29c1d760badfa6/README.md)及 [Anthropic 公开形式化仓](https://github.com/anthropics/formal-math/blob/487d55985d80f85f6b749248c513ec43eae38336/README.md)。采用可检查的条件分解、独立重放及原假设与算术核验分开记录的做法。无非公开推理材料。上述来源未提供本项目所需的普通各向同性原运行的统一低窗估计。

[24 条新增 Lean 命题](BandLoss.lean)核验有理恒等式、清分母后的整数界及七个行列式比较。群积分、谱表示、极限、统计取样及极值证明采用纸面论证。
