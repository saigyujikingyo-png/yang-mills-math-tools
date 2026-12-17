# 小方盒的谱计数和早前反例的检验

固定 [FOUR](FOUR.md) 的应用范围。记 \(X\le1\) 为空间立方边长，\(u=X/m\)、\(m\ge1\)，\(h\ge0\)。记
\[
  D=1+\log(1+h+\log(m/X)).
\]
对真实热表，沿 \(P_h\) 取无限端或普通有限端，均有
\[
 \begin{split}
 0\le X^4 P_h(\infty,X,X,X)&\le C D^P,\\
 \log\mathscr Z_h(X/m;X^3)&\le C m^3 D^P,\\
 H_h(X/m;X^3)&\le C m^3 D^P,\\
 \log{\cal N}_{h,X^3}(E)&\le
   C(1+XE)^{3/4}
        [1+\log(1+h+\log(1/X)+\log(1+XE))]^P .              \tag{N1}
 \end{split}
\]
各常数可增大。\(h=0\) 时无需 [REBASE](REBASE.md)。\({\cal N}\) 计全部重数，包括所有绕行和内部对称性扇区。

第一项是 (Q1')。第二项按
\[
  \log\mathscr Z_h(u;X^3)=u X^3[P_h(u,X,X,X)-P_h(\infty,X,X,X)]
                           \le u X^3 P_h(u,u,u,u)
\]
及 (Q1')。第三项用 \(H(u)\le 2\log\mathscr Z(u/2)\)。最后取 \(m=(1+XE)^{1/4}\)，由
\(\log {\cal N}(E)\le uE+\log\mathscr Z(u)\) 得到。

特别地，固定 \(h\) 和 \(C_0>0\)，任意 \(\epsilon>0\)，随 \(X\downarrow0\)
\[
            {\cal N}_{h,X^3}(C_0/X)=o(X^{-\epsilon}),
       \qquad
            \mathscr Z_h(X;X^3)=o(X^{-\epsilon}).                 \tag{N2}
\]
这也适用于随 \(X\) 变化、满足
\(\log(1+h)=(\log(1/X))^{o(1)}\) 的正向裸位移，前提是采用 REBASE 的纸面拆包。此处小方盒中连 \(e^{\epsilon\log(1/X)}\) 级别的普通迹也已排除。

## 以前的低温表

[第 86 轮 TABLE (D17)–(D18)](../physical-dimension86/TABLE.md) 中的小方盒，取 \(t=X,\ V=X^3\)，每根空间轴的
\[
               \log\widetilde B(tV/L_i^2)
                      =d \log(1/X)+O(1),\qquad d=26.
\]
三根同时相加，故 \(S(X;X^3)\ge3d\log(1/X)-O(1)\)。[EXACT (E5)](../physical-dimension86/EXACT.md) 仍有这三项，其附加振子给非负费用。加正质量因子的版本同样超出 (N2)。这次排除甚至不需给表附加动量标号。第 86 轮还曾由有限接缝另行排除其中若干赋标方案。

广一点，若有一列小方盒含全部 \(1\le n\le X^{-\alpha}\) 的计重激发，且各自能量至多 \(C X^\kappa n^\gamma\)，其中 \(\gamma>0,\ \kappa>-1,\ \alpha>0\)，取 \(\eta=\min(\alpha,(1+\kappa)/\gamma)>0\)。前 \(\lfloor X^{-\eta}\rfloor\) 项在 \(C/X\) 内，违反 (N2)。这个检验同样适用于只在热谱内嵌这一组激发，未假定其与其余自由度独立。没有证明任意低温 \(t^{-2}\) 的压强表必含这一类小盒激发，因而还不能改善指定大盒的幂次。
