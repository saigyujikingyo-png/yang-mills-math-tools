# 第 25 轮资料侧　十二次面词的第三方向与快度相位实积分

[研究入口](math_tools/handoffs/2026-12-03/character-shift/README.md) · [同臂和夹角](math_tools/handoffs/2026-12-03/character-shift/ANGLE.md) · [四边字符](math_tools/handoffs/2026-12-03/character-shift/CHARACTER.md) · [可测余项](math_tools/handoffs/2026-12-03/character-shift/SWEEP.md) · [快度相位](math_tools/handoffs/2026-12-03/character-shift/ABEL.md) · [来源](math_tools/handoffs/2026-12-03/character-shift/AUDIT.md)

普通 SU(2) 有限热圆，原十二次面词的两时距半侧校正 J=58 可取 10^−85。三列给出独立的显式下端。另在匹配后的连续平面正谱上，用同源正时间配对核算快度相位的实平移误差。无新生产统计，均未证明指定连续真空的共同质量间隙。

~~~sh
sha256sum --quiet -c SHA256SUMS
OPENBLAS_NUM_THREADS=1 python3 -B math_tools/handoffs/2026-12-03/character-shift/check.py --full --lean
python3 -B math_tools/handoffs/2026-12-03/character-shift/bounds.py --squared 2.02749e-85 --target 1e-85
~~~
