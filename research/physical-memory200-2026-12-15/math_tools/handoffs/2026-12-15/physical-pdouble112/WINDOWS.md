# 小下降层能连续出现多长

沿用[主稿](README.md)。给定固定 \(x>0,K>0\)，每层可以独立选正紧盒内的 \(S_m\)，令 \(H_m=X_{S_m,m}(1)\)，\(T_m=\sqrt{H_m}\)，只在 \(T_m\ge2\) 时读 \(R_m,U_m\)，定义同主稿。下文 \(p_m^{(x)}\) 只在本页缩写为 \(p_m^*\)。

对每个 \(\epsilon>0\)，有固定 \(\delta\in(0,1)\) 和 \(C<\infty\)，使得充分晚的任一连续层区间 \([l,l+N)\) 上，若每层均满足
\[
                 R_m\le\delta H_m,\qquad U_m p_m^*\le K ,
\]
则
\[
 \boxed{\quad N\le
       (\tfrac12+\epsilon)\log_2\log(2H_l)+C .\quad}               \tag{B19}
\]
由 [A10](../physical-atomaudit111/TIME.md) 和 B4 的 Cauchy 估计，第二项可换成 \(R_m(p_m^*)^2\le K\)，只改变常数。无需 \(b_n\to0\)。这里限制的是整段连续满足条件的长度，[A14](../physical-atomaudit111/TIME.md) 则在其不同的上端下排除任意增长区间里的正比例，二者判据不同。

## 1　每个候选层都在有界步数内迫使压强上升

固定 \(1<\gamma<4\)。对于所有充分晚的 \(m\)，若 \(R_m/H_m\le\delta\)、\(U_m p_m^*\le K\)，则有 \(1\le j\le J\) 满足
\[
                          p_{m+j}^*>\gamma^j p_m^*.              \tag{B20}
\]
这里 \(\delta>0,J<\infty\) 可只依赖 \(\gamma,K,x\)、实表及紧盒。否则取 \(m\to\infty,\ \delta\downarrow0,\ J\to\infty\) 的反例，按 B1 对每个固定前缀取层下极限。然而前缀中的每项最终都使整和受
\[
                      \sqrt K\sum_{j\ge0}(\sqrt\gamma/2)^j<\infty
\]
控制，矛盾。同理，即使各 \(T_m\) 任意，B20 对 \(R_m\le\delta\min(T_m^2,H_m)\) 和相应的 \(U_m\) 仍成立。

还可事先指定 \(A>1\)，随后选 \(J,\delta\)，使每个候选层都有 \(1\le j\le J\) 满足 \(p_{m+j}^*>A\gamma^j p_m^*\)。这由同一几何和上界乘 \(\sqrt A\) 得到。不能让 \(A\) 直接依赖该层。

## 2　只在区间内部跳跃

将 \(\delta\) 缩小，使 [A4](../physical-atomaudit111/MOVING.md) 排除最小项取 \(H_m\)，并使 [N18](../physical-noatom111/TIME.md) 排除其 \(H_m\) 分支。舍去开头固定的 \(d=d(x,I)\) 层后，区间中的每个候选层都有
\[
       c H_m^{-1/2}\le p_m^*\le C_x\log(2H_m) H_m^{-1/2}.          \tag{B21}
\]
说明右端的 \(x\) 限制。当 \(x\) 至少为本层空间最长边时，逐轴非增给 \(p_m^*\le a_m(S_m)/V_{S_m}\)，再用 N18。对更小的 \(x\)，此比较在同层未必成立。取固定 \(d\ge0\) 使 \(2^d x\) 覆盖整个紧盒的边长，对 \(m-d\) 仍在区间内的层使用
\[
               p_m^*=16^d p_{m-d}^{(2^d x)}
                         \le 16^d a_{m-d}(S_{m-d})/V_{S_{m-d}} .
\]
因 \(H_{m-d}=H_m+O_d(1)\) 且 \(H_{m-d},H_m\ge4\)，得到右端。因此 B21 的上端只在舍去开头固定的 \(d\) 层后使用。下端直接由 A4 得到，对开头也成立。

从 \(l\) 开始，只要当前位置 \(m\) 满足 \(m+J<l+N\)，就按 B20 跳到 \(m+j\)。最后停在 \(e\in[l+N-J,l+N)\)，且 \(p_e^*\ge\gamma^{e-l}p_l^*\)。若 \(N\le J+d\)，增大 B19 常数即可。否则 \(e-d\ge l\)，能用 B21 上端。先用全尾 \(p_m^*\le C_x\)，得到 \(N=O(1+\log(2H_l))\)。又 \(H_m=h_m+O(1)\) 且相邻 \(h\) 之差有界，故 \(H_e=H_l+O(1+\log(2H_l))\)，在大 \(H_l\) 时可比。有界 \(H_l\) 已经得到有界长度。于是
\[
        \gamma^{N-J}\le p_e^*/p_l^*\le C_x'\log(2H_l).
\]
取 \(1/\log_2\gamma<1/2+\epsilon\) 即得 B19。全程用于上端的层都在区间内，不假设越过区间右端后还有候选层。

B19 仍允许长度小于该尺度的连续区间，也没有把 \(U_m p_m^*\le K\) 从假设中去掉。
