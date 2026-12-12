# 用原面弦直接作正权

本页及 [LOW](LOW.md) 对任意固定紧连通矩阵群成立，度量由忠实酉表示的归一迹给出。记 \(d=\dim G\)，空间周期均不小于四，\(V=\prod_i L_i,\ L=\max_i L_i=h^{-o(1)},\ h=\beta^{-1/2}\)。沿用 [TRANSFER (1002)](../small-flat71/TRANSFER.md) 的原始未投影算子 \(B_h\)、概率 Haar 和电归一。\(P(L)\) 表常数固定的正多项式上界，可逐式改变。取
\[
 \delta=h^{99/100},\qquad \sigma=h^{49/50},\qquad r_0=h^{7/15}.
\]
下文给出 [SCHUR](SCHUR.md) 的另一种做法。它不用找正则平坦场，在非阿贝尔中心化子跳秩处同样适用。

## 1　局部接口

写
\[
 R_X=(P_p(X)-I)_p,\quad C_X\eta=\left.\frac d{dt}R_{e^{t\eta}X}\right|_{t=0},
 \quad D=C_X^* C_X,\quad P=C_X C_X^* .
\]
\(R_X\) 在所有几何面的实矩阵环境空间，真实单端磁作用是 \(\|R_X\|^2/2\)。对整场的实非负 \(P(L)\)-Lipschitz 权 \(\phi\)，考虑对称核
\[
        K(X,Y)=B_h(X,Y)\cosh\big((\phi(Y)-\phi(X))/h\big).
\]
在固定可测集 \({\cal A}\) 的双端压缩内，仅保留
\[
       \|R_X\|,\ \|R_Y\|,\ \operatorname{dist}(X,Y)\le\delta          \tag{C1}
\]
的子核 \(K_0\)。其余核范数至多 \(\exp(P(L)-c h^{-1/50})\)，全核范数至多 \(\exp(P(L))\)，与 [SCHUR 第 1 节](SCHUR.md) 相同。对每个活跃 \(X\) 假设有同一个实向量 \(\zeta=\zeta(X)\) 和 \(a=a(X)\in[r_0/2,\pi]\)，对本行所有保留端点 \(Y=e^\eta X\) 满足
\[
 |\phi(Y)-\phi(X)|\le|\zeta\cdot\eta|+P(L)\delta^2/\sqrt a,
               \qquad \|C_X\zeta\|\le P(L)\delta/\sqrt a .           \tag{C2}
\]
这里不要求 \(\zeta\) 正交于全部非零频率。在 [ALCOVE](ALCOVE.md) 中 \(a\) 将是有计费的最小根角。

定义三个实函数和一个正权
\[
 \begin{split}
 k(t)&=\sqrt{1/(t+\sigma)+1/4},\qquad m(t)=t k(t),\\
 f(t)&=2\{\sqrt{1+m(t)^2}-1\},\qquad
 W(X)=\exp\left(-\frac{\langle R_X,k(P)R_X\rangle}{2h^2}\right).
 \end{split}
\]
则每一行满足
\[
 \boxed{\quad
 \log\frac{\int K_0(X,Y)W(Y)\,dY}{W(X)}
 \le \tfrac12\|\zeta\|^2-\tfrac12\operatorname{Tr}\omega(f(D))
                    +P(L)h^{97/100}/a .
 \quad}                                                            \tag{C3}
\]
零行按负无穷处理。这里
\(\omega(t)=2\operatorname{arsinh}(\sqrt t/2)\)。
本式的用处在于 \(f(t)\ge(t-\sigma)_+\)，同时有足够的原磁余量控制 \(W\) 随基点移动。

## 2　精度变化与磁余量

谱变量 \(t\) 只取 \([0,C]\)，因为每张面和每条边的关联数有界。设 \(b(t)=f(t)/t\) 对 \(t>0\) 且 \(b(0)=0\)。由
\[
           (t-f(t))(1+(t+f(t))/4)=\frac{t\sigma}{t+\sigma}
\]
得到 \(0\le f(t)\le t\)，\(t-f(t)\le\sigma\)，以及
\[
                    1-b(t)\ \ge\ c_0\,\frac{\sigma}{t+\sigma}       \tag{C4}
\]
对某个固定 \(c_0>0\) 成立。

令 \(A=P+\sigma I\)，加撇号表示用 \(Y\) 作基点。由
\(\|C_Y-C_X\|_{\rm HS}\le P(L)\delta,\ \delta\ll\sqrt\sigma\)，有
\(A/2\preceq A'\preceq2A\)，这可对
\(\langle v,Av\rangle=\|C_X^*v\|^2+\sigma\|v\|^2\)
用三角不等式核对。关键的变化估计为
\[
       \|(A')^{1/2}(k(P')-k(P))A^{1/2}\|_{\rm op}\le P(L)\delta .    \tag{C5}
\]
证明时对 \(C_X,C_Y\) 作自伴扩张
\(\mathcal B_X=\left(\begin{smallmatrix}0&C_X^*\\C_X&0\end{smallmatrix}\right)\) 等。
对任意实数 \(x,y\) 有
\[
 \sqrt{x^2+\sigma}\sqrt{y^2+\sigma}
          |k(x^2)-k(y^2)|
     \le |\sqrt{x^2+\sigma}-\sqrt{y^2+\sigma}|\le |x-y|.
\]
第一步因 \(t\mapsto\sqrt{t^2+1/4}\) 为一阶 Lipschitz。将两个自伴扩张分别对角化，在左、右本征基之间使用该标量界，各项再乘相应本征基内积。取平方和得整块 Hilbert–Schmidt 上端 \(\|\mathcal B_Y-\mathcal B_X\|_{\rm HS}\)。其右下角就是 (C5) 左侧的矩阵。

以下写 \(R=R_X,\ w=R+C_X\eta\)。由原面 Taylor 展开
\(\|R_Y-w\|\le P(L)\delta^2\)，且 \(\|w\|\le P(L)\delta\)。因此
\[
 \begin{split}
 |\|R_Y\|^2-\|w\|^2|&\le P(L)\delta^3,\\
 |\langle R_Y,k(P')R_Y\rangle-\langle w,k(P)w\rangle|
 &\le P(L)\{\delta\|A^{-1/2}w\|^2
            +\delta^2\|A^{-1/2}w\|+\delta^4/\sqrt\sigma\}.
 \end{split}
\]
第二式先在撇号基点去掉 \(R_Y-w\)，用
\(\|k(P')w\|\le C\|(A')^{-1/2}w\|\le C'\|A^{-1/2}w\|\)，再用 (C5)。
由 \(P(L)\delta=o(\sigma)\) 和平方完成，第二式最后上端可改为
\(c_0\sigma\|A^{-1/2}w\|^2/4+P(L)\delta^4/\sigma\)。

在真磁指数与 \(W(Y)/W(X)\) 中，把两端的磁平方分别减弱为
\(\langle R,b(P)R\rangle,\langle w,b(P)w\rangle\)。由 (C4)，新端点余量足以承担上述误差中依赖 \(w\) 的部分，旧端点仍保留指数
\[
              -\frac{c_0\sigma}{4h^2}\|A^{-1/2}R\|^2.              \tag{C6}
\]
电步以原边速度 \(\eta\) 参数化。由 [TRANSFER (1006)](../small-flat71/TRANSFER.md) 的 Haar 归一和弦距 Taylor 界，电概率测度以上端因子
\(\exp(P(L)(h^2+\delta^2+\delta^4/h^2))\) 乘全空间 \(N(0,h^2I)\) 控制。由 (C2) 留下 \(\cosh(\zeta\cdot\eta/h)\)，支付 \(P(L)\delta^2/(h\sqrt a)\) 的对数误差。到此的标量对数误差总计至多
\[
      P(L)\left(h^2+\delta^2+\frac{\delta^4+\delta^3}{h^2}
              +\frac{\delta^4}{\sigma h^2}+\frac{\delta^2}{h\sqrt a}\right)
                    \le P(L) h^{97/100}/a .                       \tag{C7}
\]

## 3　不在核空间的倾斜方向

只在本行的有限维线性空间作正交分解
\(R=C_X v+R_\perp,\ v\perp\ker C_X,\ R_\perp\perp\operatorname{im} C_X\)。
不需要 \(\|v\|\) 上端。\(R_\perp\) 因 \(b(0)=0\) 在减弱的磁平方中消失，在正权的两端中完全相消。在边表上有
\[
    C_X^* b(P) C_X=f(D),\qquad C_X^* k(P) C_X=m(D).
\]
故余下高斯积分就是 [SCHUR (S7)](SCHUR.md) 的两个二次型，输入 \(v,v+\eta\) 和矩阵 \(f(D),m(D)\)。由 \(m(t)^2=f(t)+f(t)^2/4\) 确知二者是相应频率的磁精度和首向量精度。放宽积分到全空间，置
\[
     B=I+m(D)+f(D)/2 .
\]
不含 \(\cosh\) 时积分恰为 \(\exp(-\tfrac12\operatorname{Tr}\omega(f(D)))\)，按此常数归一后的 \(\eta\) 为
\(N(-B^{-1}(B-I)v,h^2 B^{-1})\)。因此 \(\cosh\) 因子只多给
\[
             e^{\langle\zeta,B^{-1}\zeta\rangle/2}
               \cosh\!\left(\frac{\zeta\cdot B^{-1}(B-I)v}{h}\right).
\]
第一项至多 \(e^{\|\zeta\|^2/2}\)。第二项用
\[
 \begin{split}
   \zeta\cdot B^{-1}(B-I)v
         &=\left\langle C_X\zeta,
             \frac{k(P)+b(P)/2}{1+m(P)+f(P)/2}R\right\rangle,\\
   |\zeta\cdot B^{-1}(B-I)v|&\le C\|C_X\zeta\|\|A^{-1/2}R\|.
 \end{split}
\]
第一式在每对奇异向量上直接成立，第二式用 \(k(t)+b(t)/2\le C(t+\sigma)^{-1/2}\)。按 (C6) 完成平方，余费至多
\(C\|C_X\zeta\|^2/\sigma\le P(L)\delta^2/(\sigma a)\)。
此项也被 (C7) 的上端控制。证得 (C3)。整个积分在原边上以电概率作一次换元，未涉及选根、投影体积或正则轨道假设。
