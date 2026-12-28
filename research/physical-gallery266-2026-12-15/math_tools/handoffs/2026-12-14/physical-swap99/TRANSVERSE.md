# 横向分隔带的原迹实付

## 1　一个乘积上界

在普通四维 Wilson 圆上，取第一空间方向作新的时间。沿此方向依次是宽 \(u,g,v,h\) 的四段，总长 \(L=u+g+v+h\)。\(u,v\) 两段分别包住所读的报告 \(A,C\)，中间留出两条真正的空隙 \(g,h>0\)。连同报告需要的跨面边、附加变量都放入所用整段。可以先往外扩一个格，以下在选定格上使用扩好后的实际长度。报告可取自旧时间 0 的两个小块，也可以只由各侧整段独立生成，保留旧时间各层都无妨。

记横向首根归一转移为 \(V_t\)，\(K^\perp_t=\operatorname{tr}V_t\)。将四个分隔片依次记作 \(x,y,z,w\)。真实四片密度为
\[
 \frac{V_u(x,y)V_g(y,z)V_v(z,w)V_h(w,x)}{K^\perp_L}.
\]
其余各段内部给两端后条件独立。这只需原 Wilson 面跨一个转移步，不要求有效粗作用仍局部。正转移给 \(V_g(y,z)\le\sqrt{V_g(y,y)V_g(z,z)}\) 和 \(h\) 的同式。故存在概率 \(Q_A,Q_C\) 使
\[
 \boxed{\quad \pi_{AC}\le e^D Q_A\otimes Q_C,\qquad
 I(A:C)\le D,\qquad
 D=\log\frac{K^\perp_g K^\perp_h}{K^\perp_L} .\quad}               \tag{14}
\]
具体先给 \((x,y)\) 取未归一的
\[
 V_u(x,y)\sqrt{V_h(x,x)V_g(y,y)},
\]
另一对类似。每一份积分由 \(\|V_u\|_\infty=1\) 与普通 Cauchy 上控为 \(\sqrt{K^\perp_gK^\perp_h}\)。把它们各自归一，再在各自内部按真桥独立补全并生成报告即是所需两份概率。KL 链式 \(D_{\rm KL}(\pi_{AC}\Vert Q_A Q_C)=I(A:C)+D_{\rm KL}(\pi_A\Vert Q_A)+D_{\rm KL}(\pi_C\Vert Q_C)\) 给第二项。这不是把真实边缘的最坏似然比假设为有界。

如需只用正整数配分给上端，可分别用 \(\log K^\perp_t\le-\log p^\perp_t\) 并丢去分母，\(p^\perp_t\) 是 \(t,2t\) 两个普通横圆的纯度。保留分母更好。若用未归一的横向配分，实际归一关系为
\[
 \exp D=\frac{Z^\perp_g Z^\perp_h}{Z^\perp_L}\lambda_\perp^{u+v}
   \le \frac{Z^\perp_g Z^\perp_h}{Z^\perp_L}
                  (Z^\perp_a)^{(u+v)/a},\qquad a>0,                 \tag{15}
\]
其中 \(Z^\perp_t=\lambda_\perp^t K^\perp_t\)，\(\lambda_\perp\) 按单位时长计。\(Z^\perp_{2a}/Z^\perp_a\) 只能从下方逼近 \(\lambda_\perp^a\)，不能放到 (15) 的上端。选 \(a=L\) 时只用三个正圆且四体积相消。

## 2　原提取的增长率

在原 \(R^3\) 空间取旧时间长度 \(s\)，横向截面为 \((R,R,s)\)。沿指定的固定盒细化，调用 [P6](../../2026-12-12/physical-thermal85/PRESSURE.md)，在 \(1\le g,h\le R,\ s\ge1\) 有
\[
 \limsup_{\rm refine}D \ \le\ C R^2s\,(1/g+1/h).                 \tag{16}
\]
这里先固定 \(R,s,g,h\) 的物理值后细化，长度取整误差在该极限消失，常数与随后取的大 \(R\) 无关。若取 \(s=C_0\log R+O(1)\)，两条宏观空隙使这一整笔上端为 \(O(R\log R)\)。即使只留两条固定的正物理宽度空隙（可取至少 1），总费用仍为 \(O(R^2\log R)\)。换轴只用于支付同一真实圆中两报告的联结，结论回到原 \(R^3\) 的旧时间方向。

对 \(k\) 个小块只要每对有一个这样的分隔方向，方向可随对改变。用于 (14) 的辅助 \(Q_A,Q_C\) 不要求在不同对间一致。所测的所有条件态和边缘却都取同一张原片、同一裸格、同一组耦合。这个区别使 [PACKING](PACKING.md) 的小块计数可以同时使用三根轴。

