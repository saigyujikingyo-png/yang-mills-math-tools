# 有号时间组合与不依赖总秩的整数恢复

采用 [FLAT](FLAT.md) 的记号和同一张真实表。以下假设
\[
                J_n\to0,\qquad K_n(1)J_n=O(1).                    \tag{17}
\]
写 \(\lambda_{ni}=a_n-w_{ni}\)，含首指数。令
\[
 L_n(t)=\sum_{i:\,\text{至少一坐标标记为奇数}} e^{-t w_{ni}} .
\]
这个定义只需三份半平移。记原普通配分插入第 \(b\) 向半平移后的值为 \(Z_n^b\)，则
\[
       2 L_n(t)\le
       K_n(t)\sum_b[1-Z_n^b(t)/Z_n(t)]
                         \le6 L_n(t).                             \tag{18}
\]
同一个编号若有多个奇标记，在中间会重复。以下得到
\[
 \boxed{\quad
       L_n(5/4)\to0\quad\Longrightarrow\quad
       \text{存在严格初值，因而 }\inf_\xi\Delta_\xi>0 .
       \quad}                                                    \tag{19}
\]
还可把 \(L_n(5/4)\to0\) 换成每个固定有限能窗内的奇标记最终全部消失。
整个结论保留[原相接口](../physical-roofaudit100/BRIDGE.md)的前提。

## 1　只用绝对二阶余量

(17) 由 [ANGLE (7)](ANGLE.md) 给 \(d_n=O(1)\)，故 [FLAT](FLAT.md) 全部适用。
在该页 (13) 逐个保留本步半缝的奇标记，沿相同实支搬运后仍为奇，
故
\[
 \sup_{24\le t\le32}
    |Z_n(t)-Z_{n+1}(t/16)|
       \le C(L_n(5/4)+L_{n+1}(5/4)) .                              \tag{20}
\]
这里 \(Z_n(t)\) 本身可无界。下一步不会把 (20) 先除以它。

存在固定 \(B\ge0\) 使 \(\lambda_{ni}\le B\)，且
\[
    \sup_n\sum_i \lambda_{ni}^2 e^{v\lambda_{ni}}<\infty
                      \qquad(5/4\le v\le20)                      \tag{21}
\]
在整个所列区间一致。确实 \(\lambda_{ni}=\gamma_n+\log p_i\)，
\(h_n|\gamma_n|=O(1)\) 由 FLAT (15)。在 \(p_i>1/2\) 上有 \(p_i\le e^{\sup\alpha_n}\)，
故 \((\log p_i)^2\ll (p_i-1)^2\)；在 \(p_i\le1/2\) 上有
\(p_i^{1/4}(\log p_i)^2=O(1)\)。使用 FLAT (9)–(10) 及 \(h_nJ_n=O(1)\) 即得。
没有假设绝对一阶矩有界。

## 2　只在 \(24\) 到 \(32\) 之间选节点

固定任意 \(\delta>0\)。令 \(\chi(\lambda)\) 在 \(\lambda\le-2\delta\) 时取零，在 \(\lambda\ge-\delta\) 时取一，中间线性插值。
对任意 \(\epsilon>0\)，有有限实线性组合
\[
  V(\lambda)=\sum_j c_j e^{t_j\lambda},\qquad
 24\le t_j\le32,\quad \sum c_j=1,\quad\sum c_jt_j=0 ,
\]
使
\[
     |\chi(\lambda)-V(\lambda)|\le
                 \epsilon\,\lambda^2 e^{20\lambda}
                         \qquad(\lambda\le B).                    \tag{22}
\]
节点和乘子均可依赖 \(\delta,\epsilon,B\)，不依赖 \(n\) 及热秩。

先取 \(V_0=4 e^{24\lambda}-3 e^{32\lambda}\)，恰好匹配原点值和导数。
把 \(\chi-V_0\) 除以 \(\lambda^2 e^{20\lambda}\)，在零点连续补值，得一个连续函数，在负无穷趋零。该空间中 \(e^{a\lambda}\)，\(4<a<12\) 的实线性包稠密。令 \(x=e^{\lambda-B}\in[0,1]\)。闭包包含 \(x^a\) 对给定开区间内的全部 \(a\)，由指数差商也包含
\(x^a(\log x)^k\)。对 \(|s|<a\) 展开 \(x^{a+s}\)，级数在 \([0,1]\) 一致收敛，因为
\(\sup x^a|\log x|^k/k!\le a^{-k}\)。
反复扩展包含所有正幂，再用在零点去常数的多项式逼近。
最后把 \(\lambda^2 e^{t\lambda}\)，\(24<t<32\)，换成关于 \(t\) 的对称二阶差商。除以权 \(\lambda^2 e^{20\lambda}\) 后误差一致趋零，可用四次 Taylor 余项和
\(\sup_{\lambda\le B}\lambda^2e^{(t-20-|r|)\lambda}<\infty\)，其中步长 \(r\) 足够小。每个差商严格消去常数和一阶项。取有限次逼近即得 (22)。

## 3　按整数反推

把 (22) 分别施于 \(\lambda_{ni}\) 和 \(\lambda_{n+1,i}/16\)。
第二处的指数时长是 \(20/16=5/4\)，两处求和的误差都由 (21) 上控为 \(C\epsilon\)。
用 (20)，每个固定组合的差趋零，最后令 \(\epsilon\downarrow0\)，得到
\[
          \sum_i\chi(\lambda_{ni})
                    -\sum_i\chi(\lambda_{n+1,i}/16)\longrightarrow0 .
                                                                    \tag{23}
\]
这里没有移动无限阶的外推与原格极限的次序。设
\(R_n(b)=\#\{i:\lambda_{ni}\ge-b\}\)。由 \(\chi\) 的截断及 (23)，
\[
        R_{n+1}(16\delta)\le R_n(2\delta)+o(1).
\]
两端为整数，故对每个固定 \(\delta\) 最终有
\[
               R_{n+1}(16\delta)\le R_n(2\delta)
                                      \le R_n(16\delta).          \tag{24}
\]
取 \(\delta=1\)。由 \(\gamma_n\to0\)，FLAT (10) 中 \(p_i>1/2\) 的编号最终都计入 \(R_n(16)\)，故 \(h_n\le R_n(16)+O(1)\) 有界。于是短圆 \(K_n(1)\) 有界。
原几何 \(\zeta=4^{-2}+8^{-2}+32^{-2}<1\)，由[第 102 轮 §5](../physical-coldpose102/README.md)
和 [BRIDGE](../physical-roofaudit100/BRIDGE.md) 得严格初值和原相结论。

## 4　反向见证与可替换输入

由 [ANGLE (5)](ANGLE.md) 及 (17)，\(L_n(1)\le M_n(1)\le C\)。
若每个固定能窗内最终都没有奇标记，则
\(L_n(5/4)\le e^{-W/4} C\) 对任意固定 \(W\) 最终成立，给 (19)。
相反，在 (17) 下没有严格初值时，必有某个有限 \(W\) 和无穷多个 \(n\)，其上存在至少一个奇标记，且
\[
                      c_0\le w_{ni}\le W .                       \tag{25}
\]
下端来自 ANGLE §3 的相位试向量。对任一正整数 \(k\)，同一只盒上至少有 \(k\) 对不同的非零整数标记
\(\pm j\mathbf m\)（\(1\le j\le k\)），各对能量相等且不超过 \(j^2 W\)。这仍是[相位试向量](../../2026-12-13/physical-shear86/HARMONIC.md)和实共轭的后果。
正负标记给两个编号；不同 \(j\) 的能量可以相撞。
尤其只用普通热谱时，若对每对 \(0<c<C<\infty\)，充分晚的 \([c,C]\) 内全是单重能级，则也得严格初值。

## 5　哪些尺度必须有奇标记

在 (17) 下，无须预设缺少严格初值。对每个固定 \(\delta>0\)，存在 \(W_\delta,C_\delta<\infty\)。
记 \(I_n(W)\) 为「第 \(n\) 层有 \(w_i\le W\) 且至少一个坐标标记为奇数」的指示数。
记 \(V_n(\delta)\) 为满足 \(2\delta<w_{ni}-a_n\le16\delta\) 的编号总数，含全部重数。则对任意 \(N>m\ge0\)，
\[
 \boxed{\quad h_N-h_m+\sum_{n=m}^{N-1} V_n(\delta)
          \le C_\delta\left(1+\sum_{n=m}^N I_n(W_\delta)\right).
        \quad}                                                     \tag{30}
\]
这里用 \(w-a\) 计壳层，用真空归一的 \(w\) 检测奇标记。

确实，先令 (22) 在 (21) 中两次求和的总误差小于 \(1/4\)，固定该组节点。即使 \(L_n\) 不趋零，也由 (20) 得
\[
       R_{n+1}(16\delta)-R_n(2\delta)
           \le 1/4+C'_\delta[L_n(5/4)+L_{n+1}(5/4)] .
\]
若两层都没有 \(W_\delta\) 以下的奇标记，方括号至多 \(2C e^{-W_\delta/4}\)，其中 \(C\) 上控 \(M_n(1)\)。取 \(W_\delta\) 充分大使右边严格小于一，整数左端遂非正。其余步右端也有固定上界。因此左端的正部至多 \(C''_\delta[I_n(W_\delta)+I_{n+1}(W_\delta)]\)。
再由 (21) 及 \(\gamma_n\to0\) 可知 \(R_n(16\delta)=h_n+O_\delta(1)\)。具体地，取 \(0<v<\min(16\delta,\log2)/3\)，在 \(|\lambda_{ni}|\le v\) 中，充分晚的 \(p_i>1/2\) 且该编号计入 \(R_n(16\delta)\)。两种计数的对称差都在 \(v<|\lambda_{ni}|\le C_\delta\) 的某个紧窗，(21) 给该窗总数有界，再用 (10)。将上式望远镜求和即得 (30)。

若 \(h_N\ge cN\) 沿一列成立，则在该列前缀内，有固定正比例的尺度带有 \(W_\delta\) 以下的奇标记。若 \(\liminf h_N/N>0\)，这些尺度有正下密度。另一种迫使正下密度的情形是某个固定 \(\delta\) 满足 \(\liminf N^{-1}\sum_{n<N}V_n(\delta)>0\)。若没有热秩或壳层数的这种增长下端，不由 (30) 断言正密度。
