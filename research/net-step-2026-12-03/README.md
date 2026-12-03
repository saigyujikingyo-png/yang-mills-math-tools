# 固定物理时距只需支付随格步数线性增长的额外成本

接 [net-time 第 2 节](https://github.com/saigyujikingyo-png/yang-mills-math-tools/blob/cd7ef2164a38262058fd1603d562dbc63474b4f2/research/net-time-2026-12-03/math_tools/handoffs/2026-12-03/net-time/PRICE.md)。本补充给一条确定性条件推论和一个增长过快的反例。没有新统计或物理谱隙结论。

## 1　交替价格转到粗步

同一普通 Wilson 时间真空，\(0\le P\le I\)。目标列 W、中央试词列 Y，\(A=W^*W,\ E=Y^*W,\ K=Y^*Y\)。Y 取主卡完整中心得分 S 的条件像，\(G_i=\mathbb E S_0^*S_i\)。记
\[
 J_*=(G_0-G_1-G_1^*-K)/2,\qquad J\succeq J_* .
\]
主卡 (4) 给 \(Y\perp\ker(I-P)\) 及 \(Y^*P(I-P)^{-1}Y\preceq J_*\)。更一般地只需这两个结论，并可直接用可核查的上端 J。对每个正整数 b，
\[
 \frac{x^b}{1-x^b}\le\frac{x}{b(1-x)}\quad(0\le x<1)
\]
由 \(1+x+\dots+x^{b-1}\ge bx^{b-1}\) 得。比值在 \(x\uparrow1\) 时达极限，系数 \(1/b\) 在任意正转移上不能改小。因此
\[
 K\preceq Y^*(I-P^b)^{-1}Y\preceq K+J/b,\qquad
 L_b=W^*(I-P^b)W\succeq E^*(K+J/b)^\dagger E.                    \tag{1}
\]
若先有已付旧表 \(\mathcal O\)，且 \(Y\perp\mathcal O\)，原 (3) 用 \(I-P^b\) 整体替换 \(I-P\)，该旧表在同一粗步的正交收益可加。不可把原一步的旧交叉当成粗步交叉。

## 2　允许不断加列的充分条件

给试词系数矩阵 X，每一列对应 W 中同一列，保留完整的有符号乘积。检验两行
\[
 R=E^*X+X^*E-X^*KX\succeq\eta A,\qquad
 X^*JX\preceq\alpha b A,\qquad 0<\eta\le1,\quad 0\le\alpha<\infty . \tag{2}
\]
不需 \(K\) 的最小特征值。令 \(B=X^*KX\)，\(u=1-\sqrt{1-\eta}\)。第一行即 \((W-YX)^*(W-YX)\preceq(1-\eta)A\)，三角不等式给 \(B\succeq u^2 A\)。在 (1) 的变分式用 \(tX,\ 0\le t\le1\)，得
\[
 L_b\succeq t R+t(1-t)B-t^2 X^*JX/b
 \succeq [t\eta+t(1-t)u^2-t^2\alpha]A .                           \tag{3}
\]
取 \(t=\min(1,(\eta+u^2)/(2(\alpha+u^2)))\)。所得系数始终为正。若 \(\alpha\le u(1-u)\)，它等于 \(\eta-\alpha\)，否则等于 \(u^2/(u^2+\alpha)\)。取 \(\eta=1/4,\alpha=1\) 时，即使固定 \(t=1/8\) 丢掉中间正项也能给 \(1/64\)。这是粗步损失份额，不能充作慢跃迁窗质量上界。

**用于同向扩展的明确预算。** 同一 x,y,z 取向，在每个 z 边使用[四把原试词](https://github.com/saigyujikingyo-png/yang-mills-math-tools/blob/cd7ef2164a38262058fd1603d562dbc63474b4f2/research/net-time-2026-12-03/math_tools/handoffs/2026-12-03/net-time/EDGE.md)。原四列、未投影、每个位置各一套，重叠的系数先相加。每处路径向量组合的模平方至多四倍系数平方和。按 x,y 奇偶四色用主卡 (5) 丢掉 \(-K/2\)，可取 \(J=4(4+13\beta)I\)。实际 \(G_0,G_1\) 若能测得可以更好。不同取向或不同支架须重新数重叠。

固定物理 h，取 \(b a\to h\)。同组未投影原列只须
\[
 X^*X\preceq\frac{\alpha b}{4(4+13\beta)}\,A .
\]
这控制的是按原波范数归一的系数平方，不限制位置个数。若 \(\beta=O(\log b)\)，统一 \(X^*X\preceq c\,b A/\log b\) 是一种充分预算。不能用裸系数有界代替，因为 A 可能衰失。使用 J 的原式则不受试词重标影响。若存在满足第一行的 X，扣费可以直接读作最小正则化预测误差
\[
 p^*(A-E^*(K+J/b)^\dagger E)p
 =\inf_z\big\{\|Wp-Yz\|^2+z^*Jz/b\big\}.
\]
该恒等式对任意表都成立。可用回归选择系数，验收仍要另付完整交叉和选择误差。

(2) 比要求 \(\alpha\to0\) 弱。对固定正下端还可给反向诊断。若有归一方向 \(p^*L_bp\to0\)，沿任何仍保留固定正 \(\eta\) 的试词，\(p^*X^*JXp/b\) 必须发散。单个受限试词族未能维持第一行时，不能反推无隙。

## 3　反例和可检验范围

取方差为一的时间平稳高斯序列 \(Z_i\)，协方差 \(x^{|i-j|}\)。用
\[
 S_i=b^{-1}\frac{(1+x^2)Z_i-x(Z_{i-1}+Z_{i+1})}{1-x^2},
 \quad x=1-b^{-2},\quad b\ge2 .
\]
这是单点条件得分的缩放，在其余时间条件下均值为零。中央像 \(Y=Z_0/b\)，\(K=b^{-2},\ J_*=x\)。取 \(W=Z_0,\ X=b\)，空间收益刚好一，系数改权费用为 \(xb^2\)，实际 \(1-x^b\le 1/b\to0\)。若允许任何趋于无穷的因子 \(l_b\)，还可取 \(x=1-1/(b l_b)\)，缩放改为 \(1/\sqrt{b l_b}\)，系数取倒数，费用 \(x b l_b\)，损失至多 \(1/l_b\)。这只排除一般正转移上从无上界的超线性预算推出固定损失的做法。该模型没有 Wilson 局部几何。

对指定物理真空，只有在同一有限布局先匹配、再按原顺序去截止及扩盒、最后覆盖稠密正能前缀并保留共同 \(\eta,\alpha\) 时，(3) 才能给共同谱底 \(-\log(1-\gamma)/h\)，其中 \(\gamma\) 是 (3) 的正系数。上轮两个格步的数据没有支付这一输入。

## 4　复算与接口

从解压目录运行，依赖 Python 3.10 以上及随附版本的 Lean。只读取固定文件。小例子中 b=4，空间精确，额外成本等于 b 倍原分母，故保住一半。

    python3 -B math_tools/handoffs/2026-12-03/net-step/check.py --lean
    echo '{"A":[[1]],"E":[[1]],"K":[[1]],"J":[[4]],"b":4,"X":[[1]],"eta":1,"alpha":1}' | python3 -B math_tools/handoffs/2026-12-03/net-step/step.py row

[计算器](math_tools/handoffs/2026-12-03/net-step/step.py)接受整数与分数字符串。只给 A,E,K,J,b 即返回 (1)，另给 X,eta,alpha 则核 (2)，以有理数从下包住 u 后返回 (3) 及同一 t 的完整矩阵。若只持有统计区间，须把 (2) 写成联合区间检验，不能直接喂点估。自测含 2624 个粗步比较、1295 个缩放对照、七个慢序列、重复列和四项应拒绝输入。[十条 Lean 等式](math_tools/handoffs/2026-12-03/net-step/NetStep.lean)只核标量算术。来源与外部筛查沿用 12 月 3 日 [net-time 固定卡](https://github.com/saigyujikingyo-png/yang-mills-math-tools/blob/cd7ef2164a38262058fd1603d562dbc63474b4f2/research/net-time-2026-12-03/math_tools/handoffs/2026-12-03/net-time/README.md)，本补充仅以其 (4)–(5) 为输入。
