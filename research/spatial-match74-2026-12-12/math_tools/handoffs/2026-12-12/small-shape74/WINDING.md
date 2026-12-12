# 表示间配准的有限周期偏差

沿用 [同轮表示配准 (9)–(11)](../spatial-match74/MATCH.md) 的共同度量和
\[
 c_{\mathbf L}=1-\frac1V\sum_{p\ne0}\sqrt{\frac{u(p)}{4+u(p)}} ,
       \qquad u(p)=\sum_{i=1}^3(2-2\cos p_i).
\]
三边为任意整数 \(L_i\ge4\)，\(m=\min_i L_i\)，\(X_k=(L_i k_i)_i\)，
\(P_4(X)=\sum_i(X_i/|X|)^4\)。则有无长宽比限制的展开
\[
 \boxed{\quad
 c_{\mathbf L}=\frac14+
  \sum_{k\in\mathbb Z^3\setminus0}
      \left[\frac1{2\pi^2|X_k|^4}
       +\frac{4P_4(X_k)-3/2}{\pi^2|X_k|^6}\right]+O(m^{-8}).
 \quad}                                                            \tag{1180}
\]
所有求和绝对收敛，余项常数是绝对常数。特别 \(c_{\mathbf L}-1/4\asymp m^{-4}\) 对 \(m\to\infty\) 一致，因为第一项可取最短轴上的两个单位向量作下端。有限格上的严格正号另见 [MATCH §2](../spatial-match74/MATCH.md)。

## 1　环面上的 Fourier 尾

用 \(f(p)=\sqrt{u(p)/(4+u(p))}\)，在零点补零。归一 Fourier 系数为
\(\widehat f(X)=\int f(p)e^{-{\rm i}p\cdot X}\,dp/(2\pi)^3\)。
在 \(r=|p|\) 小时
\[
 f(p)=\frac r2-\frac{1}{48r}\sum_i p_i^4-\frac{r^3}{16}
                                              +O(r^5).
\]
余项的第 \(j\) 阶导数有 \(O_j(r^{5-j})\) 界，因为沿球面方向将 \(u/r^2\) 在 \(r=0\) 光滑延拓后可逐次求导。取支在单位球内、原点附近为一的径向截断。截断的余项有 Fourier 衰减 \(O(|X|^{-8})\)。确实按 \(r\asymp 2^{-j}\) 分成光滑壳层，沿 \(X\) 方向分部积分 9 次并和无导数上界取小，每层至多
\[
       C 2^{-8j}\min(1,(2^{-j}|X|)^{-9}).
\]
从 \(2^j\le |X|\) 和其补集分别求和即可。远离原点的光滑项任意次衰减。

在 \(\mathbb R^3\) 用同样归一。除 \(X=0\) 外，
\[
   \mathcal F(r^{-1})=\frac1{2\pi^2 |X|^2},\qquad
   \mathcal F(r)=-\frac1{\pi^2|X|^4},\qquad
   \mathcal F(r^3)=\frac{12}{\pi^2 |X|^6}.
\]
第一式可先乘 \(e^{-\varepsilon r}\) 作径向积分，再令 \(\varepsilon\to0\)。后二式连续用 \(-\Delta_X\)。乘 \(p_i^4\) 对应 \(\partial_{X_i}^4\)，并有
\[
       \sum_i\partial_{X_i}^4 |X|^{-2}
                         =(-216+384P_4(X))|X|^{-6}.
\]
这些齐次项改乘原点截断后，在非零大频率上只差任意次幂小量。理由是被去掉的部分远离原点，在无穷处取任意充分多次导数后绝对可积，分布求导再除以相应的非零频率即可。合并得到
\[
   \widehat f(X)=-\frac1{2\pi^2|X|^4}
          +\frac{3/2-4P_4(X)}{\pi^2|X|^6}
          +O(|X|^{-8}).                                            \tag{1181}
\]
故 Fourier 级数绝对一致收敛。全格平均保留的整数频率恰为 \(X_k\)，且 \(\widehat f(0)=3/4\) 由 [PAIR §3](PAIR.md)。以 \(1-\sum_k\widehat f(X_k)\) 写 \(c_{\mathbf L}\)，用 \(|X_k|\ge m |k|\) 即得 (1180)。

## 2　对真格隙的含义

取 [同轮表示配准 (9)](../spatial-match74/MATCH.md) 的 \(b,h_b=(bV)^{-1/3}, r_\rho,r_\sigma\)，并记 \(\Delta r=r_\sigma-r_\rho\)。取同一固定慢能 \(E>E_0\) 和相同排序分支 \(j\)，\(L=\max_i L_i=b^{o(1)},\ m\to\infty\)。若只按极限位移 \(\Delta r/4\) 作配准，仍有
\[
 \begin{split}
   \delta^\sigma_{E,j}(b+\Delta r/4)-\delta^\rho_{E,j}(b)
       ={}&\frac{h_b}{3b}\Delta r(E-E_0)
           \sum_{k\ne0}\left[\frac1{2\pi^2|X_k|^4}
            +\frac{4P_4(X_k)-3/2}{\pi^2|X_k|^6}\right]\\
         &+O_{E,\rho,\sigma}\!\left(\frac{h_b}{b}m^{-8}\right).
 \end{split}                                                        \tag{1182}
\]
事实上，(10) 的 \(h_b\) 在 \(b+\Delta r/4\) 处给首项移位
\(-h_b\,\Delta r(E-E_0)/(12b)\)。其余高阶簇矩阵在有界移位下变化被 \(O((1+L)^C h_b^5)\) 覆盖，排序用矩阵范数控制，见该文 (11)。在上述限序
\((1+L)^C h_b^5=o((h_b/b)m^{-8})\)，所以 (1180) 可直接代入。若 \(\Delta r\ne0\)，(1182) 的符号最终等于 \(\operatorname{sgn}\Delta r\)。这区分了有限格精确配准和只用体积极限常数的配准。
