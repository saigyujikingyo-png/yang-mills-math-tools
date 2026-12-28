# 有限前缀的压强和为什么必须无界

承接[移动立方 B7–B15](MOVING.md)。以下把 [A17](../physical-atomaudit111/SECTOR.md) 的短边递推直接用于 \(v=-L\lambda\) 的同层测度。每个 \(t>1\) 已有局部弱收敛，B12–B14 已独立给出有限总质量。这里无须把 \(a_n(S)/V_S\) 并入压强和。

## 1　移动旁观边的有序修正

对固定 \(1\le\tau<t<t'\)，令 \(r=(t'-\tau)/(t-\tau)\)，
\(W_m=L^2\mathcal P_m(\infty,\infty,L,L)\)。
由[第 111 轮 N19–N20](../physical-noatom111/PRESSURE.md)中逐根的 [R2](../../2026-12-12/physical-thermal85/ROOTS.md) 比较，两空间 \((t,L,L),(t',L,L)\) 按同序号配对，
\[
       v_i\le r v'_i+C_m,\qquad
       C_m=L(r-1)[a_m(\tau,L,L)+(r+1)(t-\tau) W_m].               \tag{B16}
\]
反向有 \(v'_i\le r v_i+O_{\tau,t,t'}(1)\)。此处只用 R2 的代数部分，无须 N19 的固定形状取限。由 P3 及 B8，
\[
 \begin{split}
   0\le W_m&\le2b_m,\qquad L W_m=o(1),\\
   L a_m(\tau,L,L)&\le \tau L^3 p_m^{(\tau)}
                                             +2\tau L b_m .
 \end{split}
\]
对任何固定 \(w\ge1\)，记 \(i=\lfloor\log_2 w\rfloor\)，则
\[
 \limsup_n L^3 w p_m^{(w)}
      \le\limsup_n w\,16^{-i} L^3 p_{m+i}
      \le D d_i/w,\qquad D=4c^4.                                  \tag{B17}
\]
在 B16 用 B17 于 \(w=\tau\)，故
\[
           \limsup_n C_m\le D(r-1)d_{\lfloor\log_2\tau\rfloor}/\tau .
\]
移动立方上的修正已只含 B7 中的三向无限压强。

## 2　支撑上端随短边收缩

令
\[
       u_k=\sqrt{d_{\lfloor k/2\rfloor}}+2^{-k/4},\qquad
       A_k=\sum_{i\ge k} u_i .
\]
由 B7，\(A_k\downarrow0,\ A_k\ge2^{-k/4}\)。对 \(k=\lfloor\log_2 t\rfloor\) 足够大，使 \(A_k\le1/2\) 及 \(k\ge2\)。取
\[
 \tau=t u_k,\qquad t'=2t,\qquad r=2+\frac{u_k}{1-u_k},\qquad
 M_k=\frac{2A_k}{A_{k+1}},\qquad K(t)=\frac{8D A_k}{t}.
\]
有 \(\tau\ge2^{3k/4}\)，\(r\le3\)，且
\[
 \limsup_n C_m\le\frac{2D u_k}{t},\qquad
  1-\frac{r}{M_k}
     =\frac{u_k}{A_k}\left(1-\frac{A_{k+1}}{2(1-u_k)}\right)
     \ge\frac{u_k}{2A_k}.
\]
因而 \(K(t)(1-r/M_k)\ge4D u_k/t\) 严格超过费用上极限。对每个固定 \(t\)，充分晚的层上
\[
             v_i>K(t)\quad\Longrightarrow\quad
             v'_i>v_i/M_k>K(2t).                                  \tag{B18}
\]
不要求 \(M_k\) 有统一上界。

固定 \(N\) 步和 \(B>K(t)\)。B16 的另一向让起始 \(v_i\in(K(t),B)\) 的像保留在某个固定有界闭窗 \([0,B_N]\)，端点可依赖 \(B,t,N\)。各步取同一序号，B18 给
\[
 L^{-6}\!\!\sum_{K(t)<v_i<B}v_i^2
 \le 4^N (A_k/A_{k+N})^2\,
                 \nu_{n,2^Nt}([0,B_N]).
\]
先固定所有参数再送 \(n\to\infty\)，左边用开窗下极限，右边用紧闭窗上极限。按 B14 得
\[
 \nu_t((K(t),B))
   \le C\, 4^N A_k^2\,2^{(k+N)/2}\,(2^N t)^{-6}.
\]
令 \(N\to\infty\)，再放开 \(B\)，即得 \(\operatorname{supp}\nu_t\subset[0,K(t)]\)。把 \(A_{\lfloor\log_2 t\rfloor}\) 放大为连续函数，在整数 \(k\) 取 \(A_{k-1}\)，在相邻整数间按 \(\log_2 t\) 线性插值。得到连续上端 \(\widetilde K(t)\) 且 \(t\widetilde K(t)\to0\)。

## 3　与非零性的矛盾

由 B11，\(H_*(s,t)=F(s,t)/s^2\) 是 \((1-u)du\,d\nu_t(v)\) 在 \(0\le u\le1\) 经 \(uv\) 推前所得正测度的 Laplace 变换。该测度支撑于 \([0,\widetilde K(t)]\)，并由 B12 在零点无质量。由 B15，\(H_*\) 满足[第 111 轮 N23–N27](../physical-noatom111/SECTOR.md)的全纯和一致有界假设，见[独立复核 §1–2](../physical-atomaudit111/SECTOR.md)。在足够大的右半平面应用该引理，推前测度只能支撑于零点，故它为零。于是 \(F(s,t)\) 在所有充分大的 \(t\) 和每个 \(s>0\) 恒零，与[移动立方 §4](MOVING.md)矛盾。这证明 B1。

## 4　可读出的未来增长限制

若沿小下降列 \(U p_n^{(x)}\) 有界，取任何进一步的固定偏移共同极限 \(d_j=\lim 4^{-j}U p_{n+j}^{(x)}\)。P3 使这列非增且有界。B1 要求 \(\sum_j\sqrt{d_j}=\infty\)，特别有
\[
              \limsup_{j\to\infty}
                (1+j)^2\log^{2+\eta}(2+j)d_j=\infty
                      \qquad(\eta>0).
\]
这条限制先逐个固定偏移取层极限，最后才送偏移趋于无穷。它不能改写为每个固定 \(j\) 上的逐项增长下界。若直接使用普通热迹版 B1，同样的结论对 \(\sqrt{R(T)}\) 替代 \(U\) 成立。

例如，若在待检列测得
\[
       \sqrt{R(T)}\,p_{n+j}^{(x)}=O_j(1),\qquad
       \limsup_n\sqrt{R(T)}\,p_{n+j}^{(x)}
               \le C\,4^j/[(1+j)^2\log^{2+\eta}(2+j)]
\]
对所有固定 \(j\) 都成立，则 \(R=o(\min(T^2,H))\) 已与无严格初值冲突。这个判据未对 \(a\sqrt R\) 另设上端。
