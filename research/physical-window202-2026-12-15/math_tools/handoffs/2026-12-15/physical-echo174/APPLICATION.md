# 同一批互斥平台与真实双副本

2026-12-17，EC52–56。沿 [EC1](SETUP.md) 及[共同输入 (29)、(55)–(56)](../physical-stride168/INPUT.md)。下面的推导适用于 [EC22–25](PROPAGATION.md)、[EC27–33](ECHO.md) 或 [EC46–50](BITS.md) 交出的同一批指标。它不假设给定总作用的整条壳有统一谱隙。

令 \(J\) 为保留的原号，设其补集质量至多 \(1/8\)，并在这批号上有
\[
 \sum_{j\in J}\|F_j-I_j\|^2\le C/X,\qquad
 XL^2\ell \sum_{j\in J}\|{\cal D}F_j\|^2\le C b,\qquad 0<b\le C .
 \tag{EC52}
\]
可取 \(b={\cal V}(J)+X^{-D}\) 或 \(b={\cal T}_0(\sigma)+X^{-D}\)。用 EC27 时待其额外删号后取相应的右端括号，与原有常数上端取小。用 EC50 时取其分母。给定任意小的固定删号比例也能做下文，只需相应收紧先前阈值。

## 1　保留同一批原坐标

先作点规和全格平移平均，FO1 只增加 \(C/X\) 总误差，型能不增。若需要光滑版，先用充分短的原热流，增加至多 \(1/X\) 的总均方误差。按 [EX116](../physical-press169/FOUR.md) 取
\[
 r_j={F_j^2\over 1/8+\sum_{l\in J} F_l^2},\qquad
 h_j=\sin(\pi \psi(r_j)/2),
\]
\(\psi\) 从 \(3/5\) 至 \(4/5\) 平滑升零至一，区间外保持相应常数。正号闭支撑互斥，补号的平方根可写成
\(1+\sum_j(\cos(\pi\psi(r_j)/2)-1)\)。
此映射在零向量和各独热向量的固定邻域内恒定，微分算子范数与号数无关。先除以 \((1/8+|F|^2)^{1/2}\)，再逐项平方即可验证。因此原误差事件概率仍为 \(O(1/X)\)，型能总和仍受 EC52 控制。

记 \(\mathsf H,\mathsf A,\mathsf A'\) 的列分别为 \(h_j,I_j,I'_j\) 各除以 \(\sqrt{p_j}\)。\(I'_j={\bf1}_{A'=j}\)。前一段及 EC4 给
\[
 \|\mathsf H-\mathsf A\|_{\mathrm{HS}}^2+
 \|\mathsf H-\mathsf A'\|_{\mathrm{HS}}^2\le C,\qquad
             L^2\ell\|{\cal D}\mathsf H\|_{\mathrm{HS}}^2\le C b .
\]
固定足够小的 \(\omega>0\)。再删至多 \(C\omega X\) 个原坐标，可使任意单位系数 \(z\) 同时有
\[
 \|(\mathsf H-\mathsf A)z\|^2+\|(\mathsf H-\mathsf A')z\|^2
       \le C/(\omega X),\qquad
 \|{\cal D}\mathsf H z\|^2\le Cb/(\omega Z_*\ell).
 \tag{EC53}
\]
分别按逐列平方大于 \(1/(\omega X)\)、\(b/(\omega Z_*\ell)\) 的阈值删号。误差表每点至多亮两列，梯度没有交叉，故得到对整个单位球的上端。与 EX118 一样，原 \(f_z={\bf1}_{[0,X]}(Z_*H_0)\Pi_{\mathscr G}\mathsf A z\) 还满足
\[
 \|f_z-\mathsf A z\|^2+\|(1-\Pi_{\mathcal S})f_z\|^2+
                L^2\|{\cal D}f_z\|^2\le C/(\omega X).
\]
确实 \(\mathsf H\) 的高带平方由 EC53 除以 \(X/Z_*\) 控制。原号差在低带的梯度用谱上限支付。更低的窗用平台直接估计，任意 \(d>0\) 同时有
\[
 \|{\bf1}_{(d,\infty)}(Z_*H_0)\mathsf A z\|^2
                \le C/(\omega X)+Cb/(\omega\ell d).
 \tag{EC54}
\]
对 \(f_z\) 和 \(\mathsf A' z\) 也成立。不能用 \(b\) 再缩小 \(1/X\) 的原号误差。

## 2　去掉固定空间的真留存

令 \(T=K_{\diamond,C}\) 为 [原 (29)](../physical-stride168/INPUT.md) 某一整色的真核，先后用回文角向扫描，中间给每一对同名边的六钉作用和作保和重抽。\(T\) 为正收缩。取
\(B=(\mathsf A\otimes\mathsf A)|_{\wedge^2}\)，
其列为
\((a_j\otimes a_k-a_k\otimes a_j)/\sqrt2\)，\(a_j=I_j/\sqrt{p_j}\)。
双份取同参独立原场。令 \(\mathsf H^o={\bf1}_{[0,\tau]}(H_0)\mathsf H\)，\(\tau\) 取 [OD51](../physical-order166/README.md) 许可的低带端点。由 EC53，截去高带增加的误差仍受 \(C/(\omega X)\) 控制。对 \(B^o=(\mathsf H^o\otimes\mathsf H^o)|_{\wedge^2}\)，沿 [QT33–34](../physical-quarter169/SLOW.md) 所用 OD51、[D2](../physical-dirac168/REPLICA.md) 得
\[
 \|B-B^o\|_{\rm op}^2\le C/(\omega X),\qquad
       (B^o)^*(1-T)B^o\preceq {Cb\over\omega Z_*\ell}\,I .
\]
固定空间只在原 \(B\) 上扣。原 \(Bz\) 的逐场绝对值至多 \(CX|z|\)，故 [SC4](../physical-scales159/README.md) 仍给 \(CX^2e^{-cL^4}\) 的平方上端。用 \(1-T\) 的谱投影估计 \(B^o\)，再转回 \(B\)。任意固定足够大的 \(K'\) 满足
\[
 B^*{\bf1}_{[1-K'b/(\omega Z_*\ell),\,1)}(T)B
 \succeq [1-C/K'-C/(\omega X)-CX^2e^{-cL^4}]I .
 \tag{EC55}
\]
四个颜色可共用同一批号，未令其投影交换。对任意整数 \(m\ge0\)，按[原反对称平均](../physical-stride168/INPUT.md)取全部 \(\binom M2\) 列的 \(\Gamma_m\)，只保留 EC55 的正比例列，得
\[
 \boxed{\qquad
 \Gamma_m\ge c\exp[-Cmb/(XL^2\ell)],\qquad
 \Gamma_m\le C'X^{-\kappa}\ \Longrightarrow\
               m\ge c_\kappa XL^2\ell^2/b
             \quad(\kappa>0).
 \qquad}
 \tag{EC56}
\]
第一行在去掉固定空间的平均上也成立。这里始终保留原序减换序。若 [EC47](BITS.md) 的 \({\cal I}=O(1/X)\)，到幂次小量的必要时间因而至少为 \(c_\kappa XL^2\ell^3\)。此为下端，未推断 \(1-\Gamma_{m_A}\) 的正下端。

## 3　直接由一次辅助读数迫出物理信息量

保留 EC47 的原圆两位量。若在某个 \(m>0\) 已测得 \(p(m)\ge1/4\)，令 \(r=XL^2\ell/m\)。若在整色 (29) 上已有 \(\Gamma_m\le C'X^{-\kappa}\)，令 \(r=XL^2\ell^2/m\)。两种情形分别存在固定 \(c,C>0\)，令 \(z=(cr-CX^{-D})_+\)，则
\[
 \boxed{\qquad
          {\cal I}\ \ge\ {z\over2X}\log(1+cXz).
 \qquad}
 \tag{EC71}
\]
第一种在 EC49 的删号集上使用 EC25，第二种先在同一删号集用 \(b={\cal V}(J)+X^{-D}\) 代入 EC56。两种情况都给 \(u\ge z\)，再用 EC49 的单调性即可。第二种的常数还依赖 \(\kappa,C'\)。[64 胞几何](SHORT.md) 同式取 \(D=1\)。例如已知一次单份固定错率发生在 \(m\le C XL^2\ell^a,\ a\ge1\) 时，必有 \({\cal I}\ge c_a\ell^{2-a}/X\)。仅有 [OR24](../physical-orbit173/README.md) 的很大指数时间上端不能保证 \(z>0\)。
