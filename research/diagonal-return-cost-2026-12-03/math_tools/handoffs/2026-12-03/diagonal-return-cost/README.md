# 第 26 轮资料侧　斜谱线性响应与增长导数的无隙对照

2026 年 12 月 3 日。接[主稿固定版](https://github.com/saigyujikingyo-png/yang-mills-math-tools/blob/61bd458cfafe679ca099574e4ad0324b532b9e57/research/diagonal-table-2026-12-03/math_tools/handoffs/2026-12-03/diagonal-table/README.md)和[工具侧三格缩短](https://github.com/saigyujikingyo-png/yang-mills-math-tools/blob/d2d141694a21e324c2a2597394e36ab5e9055151/research/height-table-2026-12-03/math_tools/handoffs/2026-12-03/height-table/SHORT.md)。以下均为研究推导，未新增生产链。

* [CONE](CONE.md) 在同一无限格聚点上，以二维归一自由 Green 核补零参数反向斜锥。对任意有限时间表，原横差波 \(w=p(P)v\) 与同系数空间差 \(g\) 满足 \(2\sqrt2\,\Re\langle w,g\rangle\ge\|w\|^2\)。给出全交叉矩和旧半墙校正的读法。费用仍含实际空间试词范数。
* [PRICE](PRICE.md) 复核原负侧 x=−5、同臂与 105。接工具侧 x=−3 的一半因子，保留同一旧两词和 \(Z_{421}\)，三把至少一把取回盲方向相对平方 \(>2.93069\times10^{-28}\)。普通四维各向同性 SU(2)，\(2\le\beta\le3\)，**时间真空先取，空间三边都扩张**。三列为 \(Pv,P^2v,P^3v\)，成本包含全旧墙校正。未定生产盒起效尺寸。若只改新词为上轮 Chebyshev 校正，余项次数 19 已有 \(1.30\times10^{-28}\)，不是 19 次局部热浴。
* [HEIGHT](HEIGHT.md) 复核分离物理三高度、导数一阶、\(h=L\) 的最坏损失 32.38473056%。对增长导数，\(\alpha_k/\sqrt k\to c\) 时标准最坏向前比趋 \(\exp[-hc^2/(8L)]\)。四维无质量自由标量取 \(\ell=\lceil\sqrt{k}\rceil\) 时，最坏损失趋 \(1-e^{-1/2}\)（\(h=L\)）。故换导数阶取得的固定份额不足以检验正隙。

[来源与核验界限](AUDIT.md) · [单把工具卡](card.json) · [线性读数与反例卡](small-card.json)

## 复算

在包根目录使用 Python 3、NumPy、SciPy、mpmath 及上游指定的 Lean。默认入口只作本轮数值与散列，`--full` 含工具侧 SHORT 和原 207 项的上游复算，`--lean` 仅核对命名的标量代数。

~~~sh
OPENBLAS_NUM_THREADS=1 python3 -B math_tools/handoffs/2026-12-03/diagonal-return-cost/check.py --full --lean
python3 -B math_tools/handoffs/2026-12-03/diagonal-return-cost/height.py --heights 1/2,3/4,1 --alpha 2 --h 1
python3 -B math_tools/handoffs/2026-12-03/diagonal-return-cost/height.py --tail 65536 512 16 1/2
python3 -B math_tools/handoffs/2026-12-03/diagonal-return-cost/price.py
~~~

`cone.py --moments moments.json` 可输入含 `p` 和 `C` 的对象。前者键为非负时间，后者键为 `"i,j"`。值可用分数字符串，C 至少含式 (1) 后所列 W、J、G 的全部下标。输出 `linear_pass` 只核本向量，其余方向、抽样误差、有限体积误差另付。没有文件参数时复算 375 个形式矩阵和 196 项自由格点积分。

## 还缺什么

两套结论分开用。格点侧需控制晚时同一波的 \(W/K\) 或直接控制响应平方及空间成本，传到重整化物理词。连续侧需让近零能权在同一源族上可追踪。两者都没有给出各向同性指定真空的共同物理质量下端。
