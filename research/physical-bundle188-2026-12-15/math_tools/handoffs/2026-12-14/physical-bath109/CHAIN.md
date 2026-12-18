# 同一只原圆上重叠块的传播和有界平滑

只用有限原格。设普通 Wilson 圆有 \(l=8d\) 个时间步，按正向原边的**起点时间**分层，包括时间边。所有空间周期偶数，考虑点规变不变 \(L^2\)，按需要再取某条空间轴半移的负字符。下列块表、速率和分组保持所取的平移对称。\(Q_D=I-E[\cdot\mid U_{D^c}]\)，取任意有限表的非空边集与正常数速率
\[
 H=\sum_D c_DQ_D .
\]
每个 \(D\) 的时间支撑可放进至多 \(w\) 个相邻层，\(1\le w\le d\)。记 \(D\sim D'\) 表示有公共边或某张基本面同时碰到两者，允许自身。取
\[
 b=1+\max_{D\text{ 在表中或为单边}}\sum_{D'\sim D} c_{D'},\qquad
                 m=\lfloor d/w\rfloor .                              \tag{B1}
\]
求和只用表中块。原单边率一可取 \(b=20,w=1\)。允许给原单边表再添所有共面双边、三边星或任一固定格步半径内的全部边集，速率一时 \(b,w\) 有固定上端。

还可取随格变化的表。例如所有平移的 \(w^4\) 整格立方内起点的出边，逐块速率 \(w^{-4}\)。每块有至多 \((2w+1)^4\) 个相碰平移，故 \(b\le82\)。另一例是每个时间起点连续 \(w\) 层的**整片**出边，逐块速率 \(1/w\)，有 \(b\le4\)。上述例子分开使用，合表时须按 (B1) 重新收费。每边总覆盖率有界本身不能代替 (B1)。

## 1　重叠更新可用同一对投影

把每个长 \(d\) 的八分之一圆等样划成 \(m\) 段，前 \(m-1\) 段各长 \(w\)，末段长 \(d-(m-1)w\)。从零开始的 \(8m\) 个分点编号循序排列。每个块最多碰一个分点所在层。任选一类分点为 \(E\) 的冻结层，另一类为 \(O\) 的冻结层，按编号奇偶分。将每个块分给冻结层与它不交的组，有两种选择时固定取第一组。每组在所有未冻结边另加速率 \(1/(2N)\) 的单边更新，\(N\) 为总边数。记分和 \(H_E,H_O\)，有 \(H\preceq H_E+H_O\)。

有限体积密度严格正且与积 Haar 等价，附加更新使 \(R_E,R_O\) 即两组核投影，恰好是分别给定各自冻结层的条件期望。即使原表未覆盖全部边也如此。保持一组分点层以后，各相邻分点之间独立，并且每段只依赖两端，因为每张基本面至多碰相邻两层。这里的相邻指同组的连续两个分点，之间隔一个对组分点。含时间边的电面满足这条性质。

令
\[
 B=R_E R_O R_E,\qquad A_0=(I+H_O/b)^{-1}.
\]
两者在全概率空间上都是保持常数的自伴正收缩并保正。后者是 \(e^{-tH_O/b}\) 关于 \(e^{-t}dt\) 的积分，而该半群是各条件期望乘积的概率平均。因此它们也保持读数的逐点幅度上端。

若 \(v=R_Ev,\ h=A_0v\)，则
\[
 \boxed{\quad \|h-v\|_2^2\le \langle v,(I-B)v\rangle,\qquad
       \langle h,Hh\rangle\le \tfrac b2 \langle v,(I-B)v\rangle .\quad} \tag{B2}
\]
确实，不相碰两块的条件更新交换，两个亏投影的交叉项非负。其余交叉项用 Cauchy，按每行每列的相碰速率和至多 \(b\) 得
\[
 \Re\langle H_E h,H_O h\rangle\ge-b
      \langle h,H_Eh\rangle^{1/2}\langle h,H_Oh\rangle^{1/2}.
\]
在 \(0=\langle H_Eh,v\rangle\) 中代入 \(v=h+H_Oh/b\)，故两项能量以前者不大于后者。再用
\[
 {t\over(1+t/b)^2}\le (b/4)\mathbf1_{t>0},\qquad
 (1-1/(1+t/b))^2\le\mathbf1_{t>0}
\]
及 \(\|(1-R_O)v\|^2=\langle v,(I-B)v\rangle\) 即得。全体单边时亦可用 [#108 TRACE (19)](../physical-holonomy108/TRACE.md) 的更小常数。

## 2　相隔两段的读数

设 \(F,G\) 只读两份 \(E\) 冻结层，所读两份层集间的最小循环分点距离至少 \(2m\)。可同时取中心对径的两个单片，或分别取编号 \(\{-m,m\}\) 和 \(\{3m,5m\}\) 的两组片。选冻结奇偶时使它们均在 \(E\) 内。则
\[
                  \langle G,P(B)F\rangle=P(1)\langle G,F\rangle
             \quad(\deg P\le m).                                    \tag{B3}
\]
每次交替条件期望从本组分点至多向两侧各扩一个分点。重抽对组时 \(G\) 本身保留。重抽 \(G\) 所在组时，读数尚未到达它所在的同组分点，给定对组后与它条件独立，内积不变。最后一次可到达 \(G\) 时保留 \(G\)。共 \(2m\) 次有效交替。未按实现 \(R_E,R_O\) 所需的单边模拟步数来估算传播。

### 正相关有固定比例

设 \(\|F\|_2^2,\|G\|_2^2\le v,\ \Re\langle G,F\rangle\ge q>0\)。
置
\[
       L=\log(8v/q),\qquad n=\lfloor m^2/L\rfloor,\qquad h=A_0B^nF .
\]
当 \(2n+1\ge16(v/q)^2\) 时有
\[
 \begin{split}
  \Re\langle G,h\rangle&\ge q/4,\qquad
  q^2/(16v)\le\|h\|_2^2\le v,\qquad \|h\|_\infty\le\|F\|_\infty ,\\
  \langle h,Hh\rangle&\le {bv\over2(2n+1)},\\
  \|\mathbf1_{[0,\Lambda/m^2]}(H)G\|_2^2
          &\ge q^2/(64v),\qquad
                   \Lambda=64b L(v/q)^2 .                            \tag{B4}
 \end{split}
\]
证明令 \(x=\cos^2(\theta/2)\)。\(x^n=E\cos(J\theta)\)，其中 \(2J\) 为 \(2n\) 个独立公平符号的和。每个 \(\cos(j\theta)\) 是 \(x\) 的 \(|j|\) 次多项式，(B3) 可用于 \(|j|\le m\)。由 \(\cosh t\le e^{t^2/2}\)，尾概率至多 \(2e^{-m^2/n}\)。故
\(\Re\langle G,B^nF\rangle\ge q-4ve^{-m^2/n}\ge q/2\)。
在 (B2) 用 \((1-x)x^{2n}\le 1/(2n+1)\)，正好再付 \(v/\sqrt{2n+1}\le q/4\)。最后
\[
 \|(1-\mathbf1_{[0,\Lambda/m^2]}(H))h\|^2
 \le {bv m^2\over2(2n+1)\Lambda}\le {bvL\over2\Lambda},
\]
与 \(G\) 配对即得。全程相碰块可有任意小的条件隙。

### 相关接近一

若 \(\|F\|_2=\|G\|_2=1,\ \Re\langle G,F\rangle=1-\varepsilon\)，则取 \(n=m^2,\ h=A_0B^nF\)。有绝对常数 \(C\) 满足
\[
 \boxed{\quad
 \|F-h\|^2+{m^2\over b}\langle h,Hh\rangle\le C\varepsilon,\qquad
 \|(1-\mathbf1_{[0,\delta/m^2]}(H))F\|^2
       \le C(1+b/\delta)\varepsilon .\quad}                          \tag{B5}
\]
证明用 Fejér 多项式
\[
 P(\cos^2\theta)=\left({\sin((m+1)\theta)\over(m+1)\sin\theta}\right)^2,
                  \qquad0\le\theta\le\pi/2 .
\]
它的次数为 \(m\)，\(0\le P\le1,\ P(1)=1\)，且
\[
             1-P(x)\ge {4\over3\pi^2}\min(1,m^2(1-x)).
\]
若 \(m^2(1-x)\ge2\)，直接有 \(P\le1/2\)。否则 \(m\theta\le\pi/2\)，因为 \(m\sin(\pi/(2m))\ge\sqrt2\) 对 \(m\ge2\) 成立，\(m=1\) 直接检查。展开
\[
 1-P={4\over(m+1)^2}\sum_{j=1}^m(m+1-j)\sin^2(j\theta)
\]
再用正弦弦线下端即可。由 (B3)，\(\|P(B)F\|\ge1-\varepsilon\)，于是
\(\langle F,(1-P(B))F\rangle\le2\varepsilon\)，\(\varepsilon\ge1\) 时用收缩性。因
\[
 (1-x^n)^2\le\min(1,n(1-x)),\qquad
 n(1-x)x^{2n}\le\min(1,n(1-x)),
\]
用 (B2) 和三角不等式即得第一式。对 \(h\) 用谱分解，再加 \(F-h\) 得第二式。也可对向量值函数逐分量求和。

## 3　比较的方向

每个只改 \(D\) 的平衡可逆 Markov 更新 \(U_D\) 有
\(I-U_D\preceq2Q_D\)，因为补场函数不变，正交补上的算子范数至多一。故 (B4)–(B5) 的试量上界也适用于逐块这样替换、合速率不超过两倍的情形，按常数相应计费。若在这些**更快**的整块重抽上能排除本页产生的慢读数，就已足以走[奇动量检验](ODD.md)。不需要先把整块隙从条件单边隙推出来。

此处用重新分组直接做整圆比较。没有将高概率好外场上的局部 Poincaré 不等式连续相乘，亦未删除低概率场。实际冷端能否在允许的覆盖率下排除这些慢读数，仍是待证问题。
