# 非零动量的协变频率和及单轴精确公式

取 [第 71 轮 TRANSFER](../small-flat71/TRANSFER.md) 的三维空间，三个整数周期 \(L_i\ge4\)，\(L=\max_i L_i,\ V=\prod_i L_i\)。固定紧连通群，李代数非阿贝尔简单，使用给定忠实酉表示所定的归一实 Hilbert–Schmidt 内积。记
\[
 \begin{split}
   d&=\dim G,\qquad
   -\operatorname{tr}_{\mathfrak g}(\operatorname{ad} X)^2
            =C_{\rm Ad}|X|^2,\qquad X_a=-{\rm i}\operatorname{ad}q_a,\\
   p_a&=2\pi m_a/L_a,\qquad
   u(p)=\sum_a4\sin^2(p_a/2),\qquad f(p)=\omega(u(p)),\\
   \omega(s)&=2\operatorname{arsinh}(\sqrt{s}/2),\\
   F(q)&=\sum_{p\ne0}\operatorname{tr}_{\mathfrak g_\mathbb C}
            \omega\left(\sum_a(2I-e^{{\rm i}p_a}e^{{\rm i} X_a}
                                      -e^{-{\rm i}p_a}e^{-{\rm i} X_a})\right).
 \end{split}                                                        \tag{1049}
\]
各轴取模其周期的完整一组整数。\(p=0\) 指三分量全零，扣除这一整个普通 Fourier 块，包括其中的全部颜色。\(X_a\) 在复化空间为 Hermitian。这里 \(\operatorname{tr}\) 是全迹，不除 \(d\)。共同常值规变保持李代数上的两个二次型，简单性使它们成比例，正数 \(C_{\rm Ad}\) 依度量归一。后文 \(q_a\) 始终是每条边的常值对数，整圈角另作缩放。

单轴取 \(q_j=q_k=0\)，用 \(F_i(q_i)\) 表示。定义
\[
 \begin{split}
 D_i(\mathbf L)
 &=-\tfrac12\sum_{p\ne0}\partial_i^2 f(p)\\
 &=-\sum_{p\ne0}\left[\frac{\cos p_i}{\sqrt{u(u+4)}}
             -\frac{2(u+2)\sin^2 p_i}{[u(u+4)]^{3/2}}\right] .
 \end{split}                                                        \tag{1050}
\]
令 \(n=L_i,\ a=n/L_j,\ b=n/L_k\)。不需预给长宽比，有
\[
 \boxed{\quad
 F_i(q_i)-F(0)=-C_{\rm Ad} D_i(\mathbf L)|q_i|^2+
                                      O_G(L^3|q_i|^4)
                   \qquad(\|X_i\|\le 2\pi/n).\quad}                  \tag{1051}
\]
这里和后文的群常数可依给定度量。单轴背景平坦且协变平移可交换，非零动量上的两个横向振子各给一半频率，故快振子的对数能正好取 (1049)，见 [SPECTRAL (1017)](../small-flat71/SPECTRAL.md)。若同时开非交换轴，(1049) 仍是良定义的协变标量迹，不能自动代表真实非平坦 Hessian 的全部项。

## 1　轴方向先乘

设
\[
 B(v)=(\cosh v-1)^{-1},\quad
 h(t)=\frac{\sin t}{(1+\sin^2 t)^{3/2}},\quad
 A_n=\frac{1}{2n}\sum_{r=1}^{n-1} h(\pi r/n).
\]
令 \(\mathcal I_m=\{r\in\mathbb Z:-m/2<r\le m/2\}\) 取一份对称余数，偶数时保留正端点。横动量用 \(\ell=(k,l)\in\mathcal I_{L_j}\times\mathcal I_{L_k}\) 标记。写
\[
 \begin{split}
      y&=(s,2\pi a k,2\pi b l),\qquad
      \nu_\ell=2\pi\sqrt{a^2 k^2+b^2 l^2},\qquad
      R=|y|=\sqrt{s^2+\nu_\ell^2},\\
      R_n(y)&=n\,\omega(u(y/n)).
 \end{split}
\]
则精确有
\[
 \boxed{\qquad
   D_i(\mathbf L)/n=A_n-\frac1{4\pi}
               \sum_{\ell\ne0}\int_{-\pi n}^{\pi n} B(R_n(y))\,ds .
 \qquad}                                                            \tag{1052}
\]
本页无穷积分以外的横指标均按上述有限余数求和。第一项正，第二项严格扣除。直接按 (1050) 对每个动量项判断符号会漏掉轴向抵消。

事实上，标量角 \(\theta\) 下令
\[
   U_{\mathbf L,i}(\theta)
     =\sum_{p\ne0}[f(p+\theta e_i)-f(p)] .
\]
按 \(X_i\) 特征角 \(\theta\) 含重数求和即得 \(F_i-F(0)\)。横指标为零时仅保留 \(p_i=2\pi r/n,\ 1\le r<n\)。在 \(0\le x\le2\pi\)，该轴的频率为光滑分支 \(g(x)=2\operatorname{arsinh}(\sin(x/2))\)，\(g''(x)=-h(x/2)\)。\(|\theta|\le2\pi/n\) 时所有移位仍在闭区间内，奇次 Taylor 项成对相消，四次导数有统一上端。这部分合为 \(-n A_n\theta^2+O(n\theta^4)\)。

对每个 \(\ell\ne0\)，令 \(w=4\sin^2(\pi k/L_j)+4\sin^2(\pi l/L_k)>0\)。使用
\[
 \begin{split}
 \omega(x)&=\int_{-\pi}^{\pi}\log(x+2-2\cos t)\,\frac{dt}{2\pi}
                       \qquad(x>0),\\
 \prod_{r=0}^{n-1}\!\big[x+2-2\cos(2\pi r/n+\theta)\big]
            &=2\big[\cosh(n\omega(x))-\cos(n\theta)\big] .
 \end{split}                                                        \tag{1053}
\]
由 \(x+2-2\cos t=e^{\omega(x)}|1-e^{-\omega(x)+{\rm i}t}|^2\)，第一式用收敛对数级数，第二式把单位根相乘。先用第一式增一根连续积分轴，再用第二式取 \(x=w+2-2\cos t\)，以 \(s=nt\) 变元。这份横块对 \(U_{\mathbf L,i}(\theta)\) 的贡献恰为
\[
       \frac1{2\pi n}\int_{-\pi n}^{\pi n}
            \log\{1+(1-\cos(n\theta))B(R_n(y))\}\,ds .               \tag{1054}
\]
读二次项即得 (1052)。等式对奇偶周期及任意长宽比均成立。

## 2　无长宽比限制的余项

在所有这些积分域，\(c R\le R_n\le R\)，因为每个 \(|y_j|/n\le\pi\)。有
\[
 \begin{split}
   \int_{-\pi n}^{\pi n} B(R_n)\,ds
                &\le C e^{-c\nu_\ell}/\nu_\ell,\\
   \int_{-\pi n}^{\pi n}\big(B(R_n)+B(R_n)^2\big)\,ds
                &\le C e^{-c\nu_\ell}/\nu_\ell^3 .
 \end{split}                                                        \tag{1055}
\]
对于小参数用 \(B(v)\le2/v^2\)，对于大参数用指数尾，再积分 \((s^2+\nu_\ell^2)^{-1}\) 或其平方即可。由 \(\nu_\ell\ge 2\pi n|\ell|/L\)，第二行求和至多 \(C(L/n)^3\)。用 \(0\le u-\log(1+u)\le u^2/2\) 及 \(1-\cos t=t^2/2+O(t^4)\)，(1054) 总余项至多 \(C n^3\theta^4(L/n)^3\)。加上零横块，按特征角求和，用 \(\sum\theta^2=C_{\rm Ad}|q_i|^2\) 和 \(\sum\theta^4\le C_G |q_i|^4\) 即证 (1051)。

第一行另给出
\[
           |D_i|\le C\big[n+M\log(2+M/n)+L_jL_k/n\big],
                     \qquad M=\max(L_j,L_k).                        \tag{1056}
\]
确实 \(\nu_\ell\le t,\ell\ne0\) 的个数至多 \(C[(M/n)t+(L_jL_k/n^2)t^2]\)。自最小非零量级 \(n/M\) 起按二进区间求和，至 1 为止第一项每层至多 \(CM/n\)，第二项总计至多 \(C L_jL_k/n^2\)，其余层指数求和。细长盒中不应默认所有 \(D_i\) 都是最大周期的一次量。
