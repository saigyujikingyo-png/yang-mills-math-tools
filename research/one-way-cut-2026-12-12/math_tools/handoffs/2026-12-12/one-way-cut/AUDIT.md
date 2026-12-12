# 反射三片、几何末项和多空距比较

## 一　四个活动区的标签

复核 [PRIORS (20)–(26)](https://github.com/saigyujikingyo-png/yang-mills-math-tools/blob/1ca7b6965f600d9870af1022d671d561d8373f6a/research/conditional-layer63-2026-12-12/math_tools/handoffs/2026-12-12/conditional-layer63/PRIORS.md) 和 [REPORT (41)](https://github.com/saigyujikingyo-png/yang-mills-math-tools/blob/f567c8e15846298d44bd451ec648a16f24fa8676/research/count-sewing-2026-12-12/math_tools/handoffs/2026-12-12/count-sewing/REPORT.md)。给布局号和原外部，活动盒只读相同局部面。两种布局的联合密度都分解成该乘积乘一个只读外部的因子。解除标签后仍为同一条件乘积。若两个布局在盒内扭转，或所报告的绝对时间能直接给出布局号，这一步无效。

后验 \(r_j\) 用当前四个前沿的空间键，\(r_{j+1}\) 只用下一格的前沿，不读任一当前活动缝键。它可以读活动盒的非缝坐标。先在所有被标记的活动盒上联合使用 (431)，把比较函数取成 \(r_{j+1}\)。这给 \(C s^5\ell^6\Delta_j\)，其中 \(\Delta_j=E|r_{j+1}-r_j|^2\)。逐盒各付一次同一个 \(\Delta_j\) 再相加会产生额外体积因子。再用成功子密度的共同条件律 (451)，失败密度 \(P_i-Q_i\) 和 (455) 的有限格内比较，得到 (21)。此处不把初次筛选的随机数公开。只检查从局部输入到后验的推演，基本小场输入仍取自主稿。在 [DECODE](DECODE.md) 的成功分解条件下，可直接条件重生，省去 (431)。

## 二　前瞻末项和有限变系数

设 \(V_j\) 是读到 j 的风险，\(\Delta_j=V_j-V_{j+1}\)。若报告 \(Y_j\) 在 \(j+D\) 时可读，且有 (21)，取 \(E[r_j\mid Y_j]\) 作为预测，保留 \(V_{j+D}\) 再用带参平方，即得
\[
 U_j\le V_j+(1+\theta_j)A_j\Delta_j+
              \theta_j^{-1}\sum_{d=0}^{D_j-1}\Delta_{j+d},
                    \qquad\theta_j>0 .                             \tag{20}
\]
当 \(D_j=0\) 时去末和并用 \(A_j\Delta_j\)。取公开权 \(p_j\ge0\)，\(\sum p_j=1\)，先移去起点编号 m。支撑为 \(0\le j<n\)，其外 \(p_j=0\)。置 \(K_{\rm end}=\max(n,\max_{j<n}(j+D_j))\)。只需对 \(0\le i<K_{\rm end}\) 付款
\[
 C_i=-\sum_{j>i}p_j+(1+\theta_i)A_i p_i+
                 \sum_{j\le i<j+D_j}p_j/\theta_j .
\]
零前瞻的本项使用上述较小系数。若 \(C_i\le \tau\)，\( \tau\ge0\)，则
\[
 \boxed{\quad U_Y\le(1+\tau)V_0-\tau V_{K_{\rm end}}.\quad}       \tag{21}
\]
这是有限行，可按真实成本与边界安排不同深度，并必须用确定的公开权，不能按未读布局调整。固定参数时取 \(q=1/(1+\lambda)\)，满足
\(\sqrt{A\lambda}+\sqrt{(1+\lambda)^D-1}\le1\)，
\(p_j=(1-q)q^j/(1-q^n)\)。给 \(i<n\) 的 \(\Delta_i\) 收费中 \( -\sum_{j>i}p_j=-(q^{i+1}-q^n)/(1-q^n)\)。其余项至多
\[
 \frac{q^{i+1}}{1-q^n}\{(1+\theta)A\lambda+
                 ((1+\lambda)^D-1)/\theta\}.
\]
优化括号非大于一。\(i\ge n\) 各项仍被 \(q^n/(1-q^n)\) 支付。故 \(\tau=q^n/(1-q^n)\)，恢复主稿的负末项，甚至可在 \(n+D-1\) 停止，D 为零时在 n 停。写回真实 m 时所有 \(V_i\) 的下标都加 m。对数 KL 只能在保留末项的同一实验中按原次数取极限。

## 三　不等长的两段

复核 [LAYER (49)](https://github.com/saigyujikingyo-png/yang-mills-math-tools/blob/f567c8e15846298d44bd451ec648a16f24fa8676/research/count-sewing-2026-12-12/math_tools/handoffs/2026-12-12/count-sewing/LAYER.md) 的假设为 [MOTION (15)](https://github.com/saigyujikingyo-png/yang-mills-math-tools/blob/84789753a0978fc522e1a8b06570307b96e4d38a/research/layer-score-2026-12-12/math_tools/handoffs/2026-12-12/layer-score/MOTION.md) 的同一原周期和公共切线，\(0<t<2s<R\)，固定物理盒上的 \(J_R(t)\) 有界，先细化再令混合长度趋零。沿极限子列取 \(w=A-B\) 的各段端值。对 \(s+h,\ s+h+\ell\) 记为 \(x\ge y\ge0\)，段 Hellinger 平方和记 \(D_1,D_2\)。F14 的差商保留起点倒数，给 \(D_1\ge h^2 x\)，当 \(y,\ell>0\) 时 \(D_2\ge\ell^2xy/(x-y)\)。若 \(x=y>0,\ell>0\)，第二式与有限 \(D_2\) 冲突。令 \(u=y/x\)，得
\[
 \frac{h^2(x+y)}{D_1+D_2}\le
  \frac{1-u^2}{1+((\ell/h)^2-1)u}
 \le\frac2{1+\sqrt{1-(1-(\ell/h)^2)_+^2}} .
\]
零段、零端点取极限。按两段共用 \(2(D_1+D_2)\le g_s-g_{s+h+\ell}+o(1)\)，恢复 (49) 的二分之一。若实际远空距更大，单调性只降低左端。没有用 \(H_\ell^2\) 的下界反推压力上端。

## 四　任意多个固定空距的共同最优常数

取 \(k\) 个固定正段长 \(h_j\)，端点 \(s_i=s+\sum_{j\le i}h_j\) 仍在允许的中点以前，令 \(x_i=\lim w(s_i)\)。非负权为 \(a_i\)。同一限序下，保留所有起点的 F14 给
\[
 x_i\le \left(\sum_{j\le i} h_j^2/D_j\right)^{-1}.
\]
\(D_j=0\) 后所有端点为零。即使首端点未先给定有限极限，首段倒数可去掉。沿使右端有极限的子列逐项使用即可。于是
\[
 \sum_i a_i x_i\le \mathcal K\sum_j D_j,\qquad
 \mathcal K=\min_{\substack{v_{ij}\ge0\\
             \sum_{j\le i}h_jv_{ij}=1}}
               \max_j\sum_{i\ge j} a_i v_{ij}^2 .                   \tag{22}
\]
证明对 \(p_j=D_j/\sum D\) 正且和为一，逐行有
\[
 \min_v\sum_{j\le i}p_jv_{ij}^2
              =1/\sum_{j\le i} h_j^2/p_j .
\]
零列在闭单纯形上连续延拓。上端可用任意一组 v，特别可取有理 v。精确等价可由分离给出。令 \(c_j(v)=\sum_{i\ge j}a_i v_{ij}^2\)，所有支配某个 \(c(v)\) 的向量组成闭凸上集。若常向量 L 不在其中，严格分离法向量各分量非负，归一后就是使 \(\min_v\sum p_jc_j(v)>L\) 的单纯形点。故 (22) 对这些标量不等式已最优。它没有声称 Wilson 模型实际取等。

两段取 \(a=(1,1)\) 得 (49)。三段例如 \(h=(1,1,1),a=(1,1,1)\)，取 \(v_{11}=v_{22}=1,v_{33}=1\) 其余为零，\(\mathcal K=1\) 由首段极限知锐。任何多组两空距上端若使用相同 s 和同一混合核，都可先把非负权并在同一组端点上，再乘 \((g_s-g_{s_k})/2\)。与有限格 (21) 中用于预测的权不能混用。
