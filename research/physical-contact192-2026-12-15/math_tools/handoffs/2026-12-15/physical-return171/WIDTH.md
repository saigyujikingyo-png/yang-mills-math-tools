# 随真总作用量的尾部选份数

2026-12-17。RT96–103。沿 [RT19–31](RETURN.md)、[RT32–45](TIME.md)。仍是原色、每轮均匀重配的真实 \(T_n\)，没有选相对位移。可取 \(n=2\)。下面只读一份，故 \(N=n-1\)。头两份取 \(v=Jh=h(U_1)-h(U_2)\)，\(h=e_A\) 为真片硬号。因 \(h\) 只读空间边而储备流只动时间边，RT20 后的 \(\bar v\) 对任意 \(N\ge1\) 都只与 \(h\) 差常列。照用 RT21–22，第二份仍在储备中。

## 1　只测一条过渡带

在单份原律上置
\[
 \begin{gathered}
 Y=\beta S,\quad y_0=E Y,\quad z=(Y-y_0)/\sqrt V,\quad
 W_m=\sqrt m\,D e^{-H_0}(1+mH_0)^{-1} h,\quad A_m= D Y\cdot W_m,\\
 \mathcal G_0=E\sum_{\theta\ne0}
        \frac{|\widehat{a(W_m)}(\theta)|^2}
             {4\sum_\nu\sin^2(\theta_\nu/2)}\le CL^2,\quad
       Q_m=\langle h,e^{-H_0}R_m(H_0)h\rangle .                  \tag{RT96}
 \end{gathered}
\]
最后的上端用无权 RT30 及 RT32。若换任意 \(\|h\|_\infty\le1\) 的空间读数，以下关于 \(\mathcal D_m\) 的结论照用。取 \(1\le R\le\sqrt V\)，令
\[
 E_R=\{R<|z|<2R\},\qquad
 \epsilon_R=\Pr(|z|>R),\qquad
 J_R=V^{-1/2} E\,1_{E_R}|A_m|.
\]
当 \(N\ge R^2\)，有绝对常数
\[
 \boxed{\quad
 \mathcal D_m(Jh)\ge
 c\,\frac{[Q_m-C\epsilon_R-C\sqrt m\,J_R/R]_+^2}
                             {1+\mathcal G_0/N} .
 \quad}                                                           \tag{RT97}
\]
允许 \(N=1,\ R=1\)。如把 \(N\ge R^2\) 换成 \(N\ge\alpha R^2\) 取固定 \(\alpha>0\)，常数可依赖 \(\alpha\)。特别可在原两份取任意固定 \(R\)。

证明取 \(\tau=\tau_0(z/R)\)，\(\tau_0\) 为固定光滑截断，等于一在 \([-1,1]\)，支撑在 \((-2,2)\)。由 SH34 得 \(y_0\le CV\)，故在支撑上 \(Y\le CV\)，\(|D Y|\le C\sqrt V\)。二阶起的全张量也至多 \(C_j\sqrt V\)，所以 \(|D^j\tau|\le C_j/R\) 对每个预定正阶成立。\(s=Y-y_0\)，\(B=NV/256\)，有
\[
      s^2/B\le 1024R^2/N,\qquad |s|/B\le512R/(N\sqrt V).
\]
取 \(C_0\) 固定充分大，RT17 在充分晚的格上成立。由 RT32，
\[
 m E\Omega|\tau\delta W_m|^2+\mathcal N(\tau W_m)\le C,\qquad
 \mathcal G(\tau W_m)\le C\mathcal G_0 .
\]
后式因 \(\tau\) 对每个粗胞相同，直接从 RT19 的 Fourier 和抽出。RT22 中用
\[
 q=\tau\delta W_m,\qquad b=-\frac{\tau_0'(z/R)}{R\sqrt V}\,A_m .
\]
\(\sqrt m\|\delta W_m\|_\infty\le2\) 给主项损失至多 \(2\epsilon_R\)，附加项 \(\sqrt m E|b|\le C\sqrt m\,J_R/R\)。即 RT97。特别地，为保留固定下端，只需由 \(Q_m\) 扣掉一个固定小常数，无须令上述误差都趋零。

还有一个更稀的检验。取 \(R\) 为正整数，\(2R\le\sqrt V\)，在区间 \([R,2R]\) 内任选一道宽一的带作截断，令
\[
 j_i=V^{-1/2} E\,1_{\{i<|z|<i+1\}} |A_m|,\quad R\le i<2R .
\]
任一这样的截断的导数保持有界，权只用 \(2R\) 的半径。故 RT97 中 \(J_R/R\) 可直接换为 \(\min_{R\le i<2R}j_i\)。可在两个方向分别取最小带，分别相加。这一步可以检测当概率尾较宽、但总力与试验梯度的收缩很小的情形。若 \(1-\Gamma_{m_A}\to0\) 且在原两份有 \(\mathcal G_0=O(1)\) 及 \(\epsilon_R\le c_0\) 对某个固定 \(R\) 成立，\(c_0\) 取足够小，则每个固定 \(i\ge R\) 都须有
\[
                    \liminf\sqrt{m_A}\, j_i\ge c>0.              \tag{RT98}
\]
这里单用宽一的第 \(i\) 带和 \(N=1\)。分母常数可依赖 \(i\)，但分子里的 \(C\) 只来自固定过渡形状和 \(\|h\|_\infty\)，与 \(i\) 无关。反推用 SH6 及 \(Q_{m_A}\ge1/8-o(1)\)。RT98 是绝对值的通量下端，不给代数有向通量的下端。

## 2　单份中心矩与充分份数

由 \(|D Y|\le C\sqrt V\) 在 \(E_R\) 上成立及 RT32，
\[
 J_R\le C\sqrt{\Pr(E_R)}
             (E\,1_{E_R}|W_m|^2)^{1/2}\le C\sqrt{\epsilon_R}.
 \tag{RT99}
\]
故在普通 S1 无界支和同一提取上，若 \(m=m_A\)，以下完全单份条件足以给 \(\mathcal D_m(Jh)\ge c,\ 1-\Gamma_m^{(n)}\ge c'\)：
\[
 1\le R\le\sqrt V,\quad
 \epsilon_R\le c_0\min(1,R^2/m),\qquad
 N\ge\max\{R^2,\mathcal G_0\}.                                    \tag{RT100}
\]
\(c_0>0\) 是固定小常数。令 \(M_p=E|z|^p,\ p>0\)。只要以下 \(R^2\) 不超过 \(V\)，就可取
\[
 R^2=C_p\max\{1,M_p^{2/p}, (m M_p)^{2/(p+2)}\}.
 \tag{RT101}
\]
由 Markov，两个 \(M_p\) 项各给 RT100 所需一个界。若 RT101 的右端大于 \(V\)，可改用无条件 [RT36](TIME.md)。对全部充分大的格，原真号损失的一个充分份数因而是
\[
 \boxed{\quad
 N\ge C_p\min\left\{V,\ \max\left(1,\mathcal G_0,
                    M_p^{2/p},(m_A M_p)^{2/(p+2)}\right)\right\}.
 \quad}                                                           \tag{RT102}
\]
可将外层 \(V\) 一项换为 RT39 的右端，须另用 DA1。若指定裸点上 \(\sigma^2=\operatorname{Var}(\beta S)/V=O(1)\)，则
\[
                 N\ge C\big(\mathcal G_0+\sqrt{m_A}\big)          \tag{RT103}
\]
已经够用。尤其当 \(m_A\ge V\) 时，粗略的 \(\mathcal G_0\le CL^2\) 可被 \(\sqrt{m_A}\) 吸收。更一般地，若给固定阶 \(M_p=O_p(1)\)，只按 \(m_A^{2/(p+2)}\) 付时间项。若有 \(\Pr(|z|\ge r)\le C e^{-cr^2}\) 至 \(r\le c_1\sqrt V\)，则 \(C(\mathcal G_0+\log(e m_A))\) 份足够，因 \(\log m_A=o(V)\)。给方差上界而尚未给 \(\sqrt V\) 尺度的指数尾时，不可用最后一个推论。

[RT72–82](GATE.md) 说明对有连续保和、局部一步比较和有界方差的抽象模型，\(\sqrt{m_A}\) 的必要份数确实可能出现。RT103 的充分性还用了四维原核的时间边和真实守恒分部。两者不能直接拼成 Wilson 模型的必要性。本文没有从逐裸斜率或同史无界支推出指定裸点 \(\sigma^2=O(1)\)，也没有取得固定两份上 \(\mathcal G_0\) 或 RT98 的反面。
