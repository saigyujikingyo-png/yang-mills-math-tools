# 相同的整条剪切函数，三个不同的自旋二逆矩指数

[CHARGE (56)–(68)](CHARGE.md) 的内容超出单曲线正谱、静止两通道各自的紫外首项和两个质量下缘之间的比较。可构造三个模型直接检验这一点。所有模型只指定守恒应力的真空二点，均没有原 Wilson 多点构造的声明。

取 \(L(s)=\log(e/s)\) 于 \(0<s<1\)，固定 \(\beta\ge\kappa>1\)，记三个只在此区间上有密度的正测度
\[
 d\omega=sL(s)^{-\kappa}ds,\qquad
 d\psi=s^5 L(s)^{-\beta}ds,\qquad
 d\zeta=s^2 e^{-1/s}ds .
\]
有 \(0\le\psi\le\omega\)。令 \(c=0\)，用 [SPECTRUM §3](SPECTRUM.md) 的相同两种高质量尾 \(\sigma_h,\rho_h\) 和 (31) 的正算子 \(k\)，定义
\[
 \begin{array}{c|cc}
 &\rho &\sigma\\ \hline
 {\rm I}&\rho_h+\omega&\sigma_h+\zeta\\
 {\rm II}&\rho_h+\omega-\tfrac12\psi
        &\sigma_h+\zeta+\tfrac18 k_\psi(s)\,ds\\
 {\rm III}&\rho_h+\tfrac12\omega
        &\sigma_h+\zeta+\tfrac18 k_\omega(s)\,ds .
 \end{array}                                                     \tag{69}
\]
三者的 \(d\rho_W=4d\sigma+k_\rho(s)\,ds\) 完全相同，因而 \(W,C\) 和由它们读取的全部量完全相同。新增自旋二尾至多为 \(O(s^{1-a})\)，其中 \(a=1-\sqrt{2/3}\)。两个真实紫外首项都不改变。三者的 \(m_D=m_2=0\)，低端逆二次矩均有限。

以 \(d\mu=s^{1+\delta}L^{-\gamma}ds\) 表示 \(\omega,\psi\) 中任一个。代入 (31) 作变元 \(s=ry\)，用 \(b=1+\sqrt{2/3}\) 得
\[
 \frac{k_\mu(r)}{r^{1+\delta}L(r)^{-\gamma}}
   =\frac{ab}{3(b-a)}
      \int_0^1 (y^{a+\delta-1}-y^{b+\delta-1})
              \left(1+\frac{\log(1/y)}{L(r)}\right)^{-\gamma}dy
   \ \longrightarrow\ \frac{ab}{3(a+\delta)(b+\delta)} .        \tag{70}
\]
极限严格正，支配来自 \(a>0,\ \delta\ge0\)。故 \(d\rho_W(r)\sim \frac13rL(r)^{-\kappa}dr\) 于低端。由 [MASS §5](MASS.md) 同样的变量替换和 [SPECTRUM (30)](SPECTRUM.md) 得
\[
 \begin{split}
 t^6 W(t)&\sim\frac8{3\pi^2} L(t^{-2})^{-\kappa},\\
 t^6 C(t)&\sim\frac8{9\pi^2(\kappa-1)}L(t^{-2})^{1-\kappa},\qquad
 \mathcal V(t)\longrightarrow V(6).
 \end{split}                                                      \tag{71}
\]
具体地令 \(x=t\sqrt r\)。在 \(x\le\sqrt t\) 上 \(L(r)\ge L(t^{-2})/2\)，质量矩的被积函数可由常数乘 \(x^{4+j}K_1(x)\) 支配，\(j=0,1,2\)。在 \(\sqrt t<x\le t\) 的对数损失可由指数尾吸收，其余质量段有固定正阈。再用 \(\int_0^\infty x^4K_1(x)dx=16\) 及 [MASS §2](MASS.md) 中的幂律质量矩即得。

令 \(\eta_2=\sup\{\alpha\ge0:\int_{(0,1]}s^{-2-\alpha}d\sigma(s)<\infty\}\)。三者的实际区别为
\[
 \begin{array}{c|ccc}
    &\eta_*&\eta_2&\text{是否满足 (56)–(59)、(67)、(68)}\\ \hline
 {\rm I}&0&\infty&\text{否}\\
 {\rm II}&0&4&\text{是}\\
 {\rm III}&0&0&\text{是}
 \end{array}                                                      \tag{72}
\]
第二组甚至有 \(\int_{(0,1]}s^{-6}d\sigma<\infty\)。在第一组，(68) 已被否定，(59) 也与 \(e^{-1/s}\) 冲突。在后两组，充分大的 \(R\) 上有
\[
 \sigma((0,R^{-2}])\gtrsim R^{-12} L(R^{-2})^{-\beta},\qquad
 B_N(R)\gtrsim L(R^{-2})^{1-\kappa}.
\]
前式可只积 \([R^{-2}/2,R^{-2}]\)，后式只用剩余的至少一半 \(\omega\)。若 \(RM\ge1\)，(56) 的右侧下界可取常数乘 \(R^\epsilon L(R^{-2})^{-\beta/2}\)。若 \(RM<1\)，指数项本身有固定正下界。相同低端质量窗给 (57)、(67) 的右侧下界，其中任一正幂的 \(R\) 足以吸收固定对数损失。剩下的有界 \(R\) 放大常数即可。(58)、(59) 随之成立，(68) 在这两组没有前提成立的 \(\alpha>4\)。

所以，(68) 中丢掉的四阶逆矩在目前这些**已写出的数值不等式**下不能统一改小，也不能把 \(\alpha=4\) 的边界有限性当作任一附加联合逆矩。若真实场的更强四点或高阶矩界可去掉 (67) 的损失，就可能进一步区分第二、三组。这仍然需要新输入。

