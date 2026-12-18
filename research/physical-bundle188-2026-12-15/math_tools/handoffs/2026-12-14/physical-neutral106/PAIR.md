# 总动量为零的双副本，无需测单副本非零标记

采用 [TABLE](TABLE.md) 的同一提取。固定一张空间片，先在每个副本内取电中性。以 \(K_m(t)\) 表示这张片上平移标号为 \(m\in\mathbb Z^3\) 的中性首根归一热权。记
\[
      Y(t)=\sum_m K_m(t)K_{-m}(t)
           =\sum_m K_m(t)^2 .
\]
它是独立两副本同时满足各自电中性、**总动量为零**的正整数迹。第二个等号用实共轭。该迹无需交换缝。最细格实现时，可对共同平移先取固定分母 \(q\) 的有限群平均，沿两层提取后再令分母按整除链增大。热迹尾可和给出该式。也可直接取中性平移迹实角延拓的平方积分。这里没有把有理角色的平凡性直接等同于最细格的微观整数为零。

## 1　无符号的平方迹

对任何正热迹 \(K\) 写
\[
 {\cal U}[K](t)=
 \frac{K(t)^2}{K(2t)}
 \left(1-\frac{K(3t/2)^2}{K(t)K(2t)}\right).
\]
则
\[
    {\cal U}[Y](s)\le u\quad\Longrightarrow\quad
       {\cal U}[K^0](2s)\le u(1+2u).                               \tag{N39}
\]
这是一条单空间逐点比较。选取共同本征基，并为每个向量在第二副本选其共轭向量。对每个中性编号 \(i\) 得到一个相互正交的总动量零向量，热能为 \(2E_i\)。取 \(b=Y(3s/2)/Y(2s)\) 和 \(c=Y(s)/Y(2s)\)，有 \(1\le b\le\sqrt c\)。在 \({\cal U}[Y]\) 的平方和中保留这一组，包括一份零根，得
\[
   \sum_i y_i^2(1-b y_i)^2\le u/c,\qquad y_i=e^{-sE_i}.
\]
令 \(D=\sum y_i^4\ge1,\ b'=\sum y_i^3/D,\ c'=\sum y_i^2/D,\ v=D(c'-b'^2)\)，并记 \(h=|b'-b|\)。正交分解给 \(v+D h^2\le u/c\)，故
\[
       c'=b'^2+v/D\le c+2\sqrt c h+u/c .
\]
由 \(c\ge1\) 得
\[
 {\cal U}[K^0](2s)=c'v\le(1+2h+u)(u-h^2)
                  \le u(1+2u),
\]
末步用 \(2uh-h^2\le u^2\)。两个副本使用相同的能量单位。

对 \(SU(2)\) 在原 \(u_n(4,8,32)\) 取 \(s=u_n/8\)，若每个充分晚尺度
\({\cal U}[Y](s)\le267/50000=.00534\)，则因 \(.00534(1+.01068)<.0054\)，由 [SHORT (N21)](SHORT.md) 得全部指定相的共同正隙。对一般群的 [BAND (N7)](BAND.md)，也可取 \(s=u_n/2,\ {\cal U}[Y](s)\le e^{-2M}/4\)。

## 2　一次交换缝精确读回单迹

设 \(I\) 同时反转三根空间轴，计入边的逆向，保普通实 Wilson 权、Gauss 和中性块，且 \(I\tau_\theta I=\tau_{-\theta}\)。令 \(\mathcal S\) 交换两个副本，\(P_0^{\rm tot}\) 投影到总动量零。记 \(A=\Pi T^j\)。沿每个有限格，若 \(P_0^{\rm tot}\) 对某个同时平移群取平均，则
\[
 \operatorname{Tr}\big[P_0^{\rm tot}(\tau_\theta\otimes1)
       (I\otimes I)\mathcal S (A\otimes A)\big]
                      =\operatorname{Tr}(\tau_\theta A^2).         \tag{N40}
\]
事实上先固定平均中的平移 \(g\)，用
\(\operatorname{Tr}[(B\otimes D)\mathcal S]=\operatorname{Tr}(BD)\)，
得到 \(\operatorname{Tr}(g\tau_\theta I A g I A)\)。由 \(I g I=g^{-1}\) 且 \(A\) 与平移及 \(I\) 对易，逐项化回右边。因而 [SHIFTS](SHIFTS.md) 的两种比值及 [PREFIX](PREFIX.md) 的三时长均可以在各自电中性、总动量零的双副本空间中读到。式 (N40) 有额外酉插入，不能将它称为 \(Y\)。

## 3　单副本限制

本稿没有把完整中性迹替换成单个 \(m=0\) 块。即使截面核严格正且平移为真正的圆作用，圆上热扩散 \(K(t)=\sum_{m\in\mathbb Z}e^{-t\lambda m^2}\) 的单副本零动量迹恒为一，而任意小 \(\lambda>0\) 仍有无界多的显著动量热权。相反 \(Y(t)=K(2t)\) 直接保留这些热权。这是单空间反查，未赋予四轴同表性质。保留共同几何的两个无质量反查见 [CONTROLS](CONTROLS.md)。
