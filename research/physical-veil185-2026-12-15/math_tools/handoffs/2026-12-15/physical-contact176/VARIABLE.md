# 八次坏票与有短时包络时的加强

2026-12-17。沿 [CT34–45](ISOLATE.md)、[CT46–55](MAJORITY.md)。本页最后一节另用 [B1、B12](../physical-bands140/README.md) 的定量短时包络，仍限普通轴。固定正热长版本独立成立。

## 1　固定组数

不论 \(0<\eta<1\) 如何取，都可将 CT34–55 中的组数改用
\[
 n=8,\qquad m=128n=1024,\qquad
 B=\eta\ell,\quad \gamma=B/(2\ell).
 \tag{CT56}
\]
只将**大组**校验分数记为 \(b_j\)，含 CT7 中的虚票项，\(\sum b_j=O(1)\)。先取任一保留集使 \(\max_{j\in J}b_j\le e^{-B}\)。每个坏票核的 HS 范数平方至多 \(C e^{B/2} b_j\) 由 EC3、EC14。任意选八个位置，逐个用真传递算子的范数或 HS 范数，得至少八次坏票的总质量至多
\[
 C e^{2B}\sum_{j\in J} b_j^4
    \le C e^{-B}\sum_{j\in J} b_j
    \le C'e^{-B}.                                        \tag{CT57}
\]
没有再乘 \(M\)。大组几何常数独立于 \(B/\ell\)，EC13 的费用须显式保留 \(C\ell/B\)。这也允许 \(B/\ell\) 随层趋零，只要 \(B\to\infty\)。

## 2　可变时长的参数

另加 B1、B12 的包络可在各实际整步用到 \(\gg\ell^{-1/3}\)。给定固定 \(0<\delta<1\)、\(K>8192/15\)，取
\[
 \begin{split}
  & B=A_\delta\ell^{6/7},\quad \epsilon^2=\delta B/\ell,\qquad
 r=\left\lceil{K\ell^2\over\delta B}\right\rceil,\quad
 q\sim {\Delta B\over512r},\qquad b'={\lfloor\Delta L/r\rfloor\over L}.
 \end{split}                                              \tag{CT58}
\]
原周长为一，\(\Delta>0\) 是 CT34 的固定段内长度。将 \(q\) 取 \(16/L\) 的整数倍。这里 \(q\asymp_\delta\ell^{-2/7}\)，严格大于所需最小热长。按 CT35，\(B=\eta\ell\) 与 \(r\simeq D\ell\) 给出同一比值 \(\eta/D\)。取 \(\eta=B/\ell\)，沿用 CT36 的保留条件，总分不超过 \(e^{-B}\)。由 B1、B12，平移后短组的总分至多 \(C e^{C/q^3}\)。具体在 EC3、EC7 中各次迹长及间隙至少固定倍的 \(q\)，众数在每一份空间平移上的平均错率用 B12；对主根用 EC9 的 Bessel 界，额外热重的长度至少 \(q/8\)，乘在谱上的二差对低根以 B1、上端有界的均方计，余根用同一短时热尾。若短组没有主根，按 PC62 的常数阈值判掉，无须定义该组的主向量校验。
 
有 \(q^{-3}\le C\ell^6/(\delta^3B^6)\)，其中 \(C\) 与 \(A_\delta\) 无关。故先选 \(A_\delta\) 充分大可使总分至多 \(e^{B/2}\)，再取层限。于是
\[
 H\le e^{3B/2},\quad \xi=e^{-B/2},\quad
 \tau=e^{-B/4},\quad
 {b'\over q}\log {1\over2\tau} > 8 .                      \tag{CT59}
\]
此处 \(H\) 为删号数。形成保留集后，每一行大组及短组的估计均只用该行上端、\(\|W_t\|\le e^{ct}\) 和一致的 \(c=O(1)\)，不带 \(e^{C/q^3}\)。例如对 \(\|H_j\|_{\rm HS}^2\) 的 EC3 第二界可直接用 \(U\le X_c E Y+\sqrt{U b_t(Y)}\)，该行的 \(b_t(Y)\le e^{-B}\)。校验 \(\|(W_{1/2}-I)f'_j\|\le\xi\) 已经包含在分数中。CT37 两组取对径插入，余长皆有固定正下界。
 
直接核对有 \((b'/q)\log(1/(2\tau))\to128\)。

## 3　报告与 Hodge 费用

CT39–40 仍有同一固定间隔。令 \(x=Rf'_j/\|Rf'_j\|\)。由 CT36、38 有 \(\|(S W_{b'} S-I)x\|\le C\sqrt{\xi}\)。在次根至多 \(3/64\) 的子空间上取逆且用非负定向，得
\[
 |\kappa-1|+\|u_j-f'_j\|\le C\sqrt{\xi},\qquad
            h(\zeta_j,\mu_j)\le C \xi^{1/4}.              \tag{CT60}
\]
故 CT45 的失败率一致至多 \(C(r e^{-B/2}+X e^{-15r\epsilon^2/4096})\)，至多再乘 \(\ell/B\) 仍趋零。CT50 对罕见外事件的替换误差仍只付大组 \(\sum_j\operatorname{Tr}R_j\le C e^{-B}\)。CT51 的右侧因此至多 \(C\delta+o(1)\)，\(C\) 独立于 \(\delta,A_\delta\)。CT47 改为 \(Ce^{3B/2}/X\)。按 CT27–29，新增的 Hodge 费用在取平方后至多
\[
        C e^{3B/2}\left({1\over X}+{k_0 r\ell\over D_*}\right).
\]
所以对同一 \(w_{jk}(v)\)，
\[
 \boxed{\quad
 {\log(D_*/k_0)\over\ell^{6/7}}\longrightarrow+\infty
 \quad\Longrightarrow\quad
   \sup_{0\le v\le C_0v_0}
      \sum_{j,k}w_{jk}(v) h^2(\mu_j,\mu_k)\to0 .\quad}     \tag{CT61}
\]
先固定 \(\delta\) 取层限，使右侧上极限至多 \(C(1+C_0)\delta\)，再让 \(\delta\downarrow0\)。逐对用 CT54 的合并，条件中将 \(k_0\) 换为 \(k_0 X\)，因为 \(\log\ell=o(\ell^{6/7})\)。同样在 CT55 的余维三、四时以 \(\rho_*^{2-d}\) 代 \(D_*\)。这比要求 \(D_*/k_0\ge X^\eta\) 弱，仍强于 \(D_*/k_0\gg\ell\)，也仍不覆盖固定比例物理厚度。
