# 共同信息与两片互信息可由不同试律支付

这里进一步改进 [OPEN (P1)](OPEN.md)，只需原时距 \(b\) 的同一份两片观测，不读取外片。先给一个对很小的费用也适用的修正。

## 1　(O2) 可以删去常数一

沿用 [OVERLAP §2–4](OVERLAP.md) 的所有记号。在该页的 (O3) 可改用
\[
                   B_X^F,\ B_Y^F\le C(B+\eta).                    \tag{S1}
\]
事实上 \(F\) 和 \(Q\) 都由距离原试律 \(W\) 很近的删取归一得到，
\({\rm TV}(F,Q)\le5\eta\)，且 \(F_{LX}\le4Q_{LX}\)。写 \(f,q\) 为它们的 \(LX\) 边缘相对 \(Q_L\otimes P_X\) 的密度，置 \(h(z)=z\log z-z+1\)，则
\[
         0\le f\le4q\quad\Longrightarrow\quad
             h(f)\le C h(q)+C|f-q|.                                \tag{S2}
\]
若 \(q<1/2\)，在 \(0\le f\le2\) 上 \(h(f)\le1\) 而 \(h(q)\ge h(1/2)>0\)。
若 \(q>2\)，\(h(f)\le1+4q\log(4q)\le C h(q)\)，最后一个比值在 \([2,\infty)\) 连续而且有有限极限。
在中段 \(1/2\le q\le2\)，若 \(f\le q\) 用连接 0 与 \(q\) 的割线得 \(h(f)\le h(q)+2|q-f|\)，否则用 \(h'\le\log8\)。这给 (S2)。
积分后用 \({\rm KL}(Q_{LX}\Vert Q_L\otimes P_X)\le B+\log(1/m)\) 即得 (S1)。密度存在来自 \(B<\infty\) 与 \(Q_X\le P_X/m\)。

在 (O5) 的均值项、(O6)、门槛 \(T\) 及 (O7) 把 \(B+1\) 全换成 \(B+\eta\)，原证明逐项成立。因 \(K_R\ge1\)，最终得到
\[
 \boxed{\quad M e^{-\gamma b}
       \le C_\gamma\big[B+\sqrt{K_R M}\,\eta\sqrt{\log(e/\eta)}\big].\quad} \tag{S3}
\]
\(\eta=0\) 直接用该页开头的无误差论证。若用接受位把 \(B\) 换成 \(O(H+h_2(\eta))\)，在比较幂次时可把误差上端换成不小于 \(R^{-D}\) 的任意所需固定精度，\(D\) 可取任意大。于是 \(h_2(\eta)\) 被 \(\sqrt M\,\eta\sqrt{\log(e/\eta)}\) 的同一上端吸收。这样 (O8)、[GUARDS (G7)](GUARDS.md) 中 \(\alpha\) 也可以为负。

## 2　分别测两个量

固定 \(C>0\)，\(b=C\log R+O(1)\)。在同一盒、同一细化、同一原圆两片 \(P_b\) 上允许两种试律。

1. \(Q^0(J,A,B)\) 有 \(\epsilon={\rm TV}(Q^0_{AB},P_b)\to0\)，
   \(\epsilon\le R^{-\beta+o(1)},\ H=I_{Q^0}(J:A,B)\le R^{\alpha+o(1)}\)，
   \(d=I_{Q^0}(A:B\mid J)\le R^{\delta+o(1)}\)。
2. \(Q^1(A,B)\) 只需
   \(\epsilon'={\rm TV}(Q^1,P_b)\to0,\ \epsilon'\le R^{-\beta'+o(1)}\)，
   \(I_1=I_{Q^1}(A:B)\le R^{\kappa+o(1)}\)。

这里 \(\alpha,\delta,\kappa<3\) 均可为负，\(\beta,\beta'\ge0\)。令
\(\lambda=\max\{\kappa,-\beta'\}\)。按原先后提取，在任意大盒、每盒任意深细化上**同时**有两种上端即可。则
\[
 \boxed{\quad
   \Delta_\xi\ \ge\ \frac1C
     \min\left\{3-\alpha,\frac{4-\lambda}{2},\frac{3-\delta}{2},
                         \frac32+\beta,\frac32+\beta'\right\}.
 \quad}                                                            \tag{S4}
\]
也可取 \(Q^1=Q^0_{AB}\)，\(I_1\le H+d\)。若 \(Q^1=P_b\)，\(\beta'\) 可任意大，\(\lambda\) 可取 \(\kappa\)。取真正指数为零的量时仍要求相应总变差趋零。对离散标记可用标记熵或对数项数上控 \(H\)。

**证明，先看候选下端乘 \(C\) 严格大于 \(3/2\) 的情形。** 在 [OPEN (P2)–(P6)](OPEN.md) 仅用第二份试律。按 \(Q^1\) 对锚点两边稀释，因此 (P3) 中的 \(H+d\) 可改成 \(I_1\)，\(\eta\le2\epsilon'\)。
在 (P7) 只用第一份试律近似中心两片并拆出标签。于是同一带的总损失至多
\[
       C_h\left[\epsilon+\epsilon'+\sqrt d+
              \sqrt{(I_1+h_2(2\epsilon'))/R}\right].               \tag{S5}
\]
第一份试律的接受位仍支付共同部分的标记信息。此时 \(\lambda<1,\delta<0,\beta,\beta'>0\)，(S5) 趋零。代入 (S3)，各项恰给 (S4)。取幂时即使误差为零，也可从任意大的固定 \(D\) 开始，绝不需对 \(\log0\) 取值。

**其余情形。** 在 [TIPS (14)](../physical-positive97/TIPS.md) 估真两片信息分位数时，只用第二份试律。其二元散度分子直接是 \(I_1+\log 2\)，误差是 \(3\epsilon'\)。到 (16) 再用第一份试律删去 \(dP_b>2dQ^0_{AB}\)，后验始终由第一份试律给出。取两误差均小于所选见证概率 \(p/100\)。由其 (15)–(18) 得
\[
       R^3e^{-\gamma b}
          \le C_p\left[H+1+
                 \sqrt{R^3(1+d+I_1/R)}\right].
\]
当 (S4) 的最小值不超过 \(3/2\)，该式已足够。两个分支都先对违反下端的指定相选择严格更小的开窗和 \(\gamma<g\)。这里没有把不同的体积提取拼合。

## 3　两个直接推论

* 若 \(1\le\alpha\le2\)，给标签后独立，另有 \(I_1\le R^{2\alpha-2+o(1)}\)，同时 \(\epsilon,\epsilon'\to0\)，则 \(\alpha\ge3/2\) 时取得完整的 \((3-\alpha)/C\)。当 \(\alpha<3/2\) 时，例如两误差都为 \(O(R^{-(3/2-\alpha)})\) 且趋零，也得到同一下端。这只比较一只普通圆的两片。充分条件并未自动从 \(H\) 的上端推出。
* 若 \(P_b\) 到一项乘积律的总变差为 \(O(R^{-\beta})\)，\(\beta>0\)，两份试律取同一乘积，令 \(\alpha,\delta,\kappa\) 任意负，得到
\[
             \Delta_\xi\ge C^{-1}\min\{3/2+\beta,\ 2+\beta/2\}.
\]
若反过来直接知道真两片互信息 \(I(P_b)\le R^{-s+o(1)}\)，\(s>0\)，则取两份均为真律，第一份标签固定，\(d=I_1=I(P_b)\)。有 \(\Delta_\xi\ge (3+s)/(2C)\)。这些式子均不需要 [CLOSE](CLOSE.md) 的对角保留假设。

以上结果把需要跨尺度估计的量留在两片概率上，没有从有限格正性推出真实的幂上端。
