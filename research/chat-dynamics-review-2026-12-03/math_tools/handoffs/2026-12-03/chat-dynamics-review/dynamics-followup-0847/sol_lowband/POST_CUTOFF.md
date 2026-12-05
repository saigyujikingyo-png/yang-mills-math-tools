# 发布前补审：08:49 弦线对价与有符号投影

固定比较头 `f2477e4887e6d1d3278ece9593b3e83222cb5249 → 54ee05708fa1926b10cdc4f286e371a77cde7a63`。GitHub 比较显示新头领先六个提交，未删除或修改先前 COL‑08–11 文件；只新增 `chord-signed-0849` 的四份 Markdown 和两份检查附件。新头提交时间为 2026‑12‑04 09:01:55 UTC。全文读取下面四篇 Markdown。未运行新增检查附件或生产链，也未独立重读该包引述的全部发行数据。[固定比较](https://github.com/saigyujikingyo-png/yang-mills-math-tools/compare/f2477e4887e6d1d3278ece9593b3e83222cb5249...54ee05708fa1926b10cdc4f286e371a77cde7a63)

## 1. COL‑12 改进同一相邻片更新的物理价格

重新核算了 §1–4。对单位圆盘上归一化对数凹密度 \(p\)，取独立 \(X,Y\) 和插值 \(Z_t=(1-t)X+tY\)，写 \(\tau=t(1-t)\)。对数凹、变量替换和 Hölder 给 \(p_t/p\le t^{-2t}(1-t)^{-2(1-t)}\le(1+2\sqrt\tau)^2\)。弦长满足
\[
\tau|X-Y|^2\le 1-|Z_t|^2 .
\]
在弦上用 Cauchy–Schwarz，权 \(w(t)=(1+2\sqrt\tau)/\sqrt\tau\)。应用密度比及弦长界后，时间积分的系数恰为 \((1+2\sqrt\tau)^2/(\tau w(t))=w(t)\)。因此圆盘方差系数为 \((\pi+2)^2/2\)。球面坐标的基能量压住这个带权圆盘梯度，角向圆周方差价为 1，二者用全方差公式合并。

真实两片 pair 的 \(Y\) 边际投影密度确为对数凹。原因是 \(|A+\beta Y|^2\) 在包含 \(A,B\) 的二维平面坐标上是仿射，而 \(\log Z(\sqrt{s})\) 的导数 \(\tfrac12 u(\sqrt{s})/\sqrt{s}\) 随 \(s\) 下降。\(u/r\le1/4,\ u'\le u/r\) 同时控 vMF 轴向和切向方差。将条件均值梯度界 \(\|\nabla g\|^2\le(\beta^2/4)\operatorname{Var}(f|Y)\) 代入球面 Poincaré，得到相邻两片任意外场的有效价格
\[
c_{\mathrm{chord}}=\frac1{1+(\pi+2)^2\beta^2/8}
\ \ge\ c_{\mathrm{rat}}=\frac1{1+(162/49)\beta^2}.
\]
外场由原普通真空合法的两片颜色条件确定。按独立 pair 张量化，因而可将这项价格代入已知 \(D_2\succeq L\)。真实比较与文中价格同向。

**对基线审阅的影响。** [REVIEW.md](REVIEW.md) 的晚态一阶判据、有限物理回证、连续同源谱匹配量词及加权坏列密度保持成立。新价格可以提高相同 \(T_{\mathrm{pair}}\) 的 \(L\)，或用于相同条件乘积中的逐柱最大合法价格。在强柱继续取 \(5/9\)，条件外域和原目标都相同。若只用统一有理价，未定价 pair 创新需要 \(a[1+(162/49)\beta^2]\) 的相对量级来支付 \(L\) 的 \(O(a)\) 下界，较旧 \(O(a\beta^4)\) 足够量级降低了两个 \(\beta\) 幂。累计价格的全坏扇区可用 \(k[-\log(1-c_{\mathrm{rat}})]\) 计价，故达到固定门槛所需的交互阶数从 \(O(\beta^4)\) 降为 \(O(\beta^2)\)。仍须验证这些扇区在同一真实低带或晚态目标上的相对方差。这个两片证明不适用于任意长柱消息。低带加权坏密度和高斯旧扫描反例没有使用这个价格。[COL‑12 原文](https://github.com/saigyujikingyo-png/yang-mills-math-tools/blob/54ee05708fa1926b10cdc4f286e371a77cde7a63/research/frontier-method-distillation-2026-12-03/chord-signed-0849/CHORD-PAIR.md)

## 2. COL‑13 与 COL‑14 的输入范围

COL‑13 在确有 \(\Pi k=\Pi d\) 的同一原旧面上，使用反射 \(2\Pi-I\) 把残差交叉项上界写为 \((\operatorname{Re}u+\sqrt{AB})/2\)，此抽象投影式和给定三标量的取等论证成立。新 \(u=\langle f,k\rangle\) 要读真实中央源与指定枝的交叉，已有共享父配置的有限枝交叉并非这项输入。原文阈值随继承的分母、成本和热尾事件而变，报告明确尚无新 \(u\) 测量。这里未将统计阈值用于本审的一阶 Gram 或跨截止结论。[COL‑13 原文](https://github.com/saigyujikingyo-png/yang-mills-math-tools/blob/54ee05708fa1926b10cdc4f286e371a77cde7a63/research/frontier-method-distillation-2026-12-03/chord-signed-0849/SIGNED-PROJECTION.md)

COL‑14 的条件 Cauchy–Schwarz、乘积 \(\chi^2\) 恒等式与可加目标的协方差预算成立。可加性适用于给定完整合法颜色外域的原始多时剪切插入，需保留每柱的时间交叉。单色 Rao–Blackwell 积分不等于给定墙的全条件均值。传播后的 \(W_N\) 也未得到逐柱可加结构。若未来单独建立了近似 \(\widehat W_N\) 的同源误差 \(\|\widehat W_N z-W_N z\|\le\eta\|W_Nz\|\) 对所有 \(z\) 成立，并验证 \(\widehat W_N^*L\widehat W_N\succeq\rho_{\rm meas}\widehat W_N^*\widehat W_N\)，可用三角不等式把 (1) 的真 \(\rho\) 取为
\[
\left[\max\{0,\sqrt{\rho_{\rm meas}}(1-\eta)-\eta\}\right]^2 .
\]
用到了 \(0\preceq L\preceq I\) 和同一个真实 \(L\)。当 \(\rho_{\rm meas}\asymp a\) 时，这要求比 \(\sqrt a\) 更小的相对误差，或者按常数明确付预算。COL‑14 未给出这个传播态的误差或密度合同。[COL‑14 原文](https://github.com/saigyujikingyo-png/yang-mills-math-tools/blob/54ee05708fa1926b10cdc4f286e371a77cde7a63/research/frontier-method-distillation-2026-12-03/chord-signed-0849/CONDITIONAL-MEAN-ERROR.md)

补审支持将新的两片价格作为同源晚态判据的可用输入。均匀的真实 Wilson 相对创新和普通真空至指定连续相的匹配仍是两个独立缺口。[新包 README](https://github.com/saigyujikingyo-png/yang-mills-math-tools/blob/54ee05708fa1926b10cdc4f286e371a77cde7a63/research/frontier-method-distillation-2026-12-03/chord-signed-0849/README.md)
