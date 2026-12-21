# LCOV records lines hit (LH) and lines found (LF) for each source file.
lines = readlines("lcov.info")
count_lines(prefix) = sum(parse(Int, line[4:end]) for line in lines if startswith(line, prefix); init = 0)
hit = count_lines("LH:")
total = count_lines("LF:")
0 <= hit <= total && total > 0 || error("Invalid or empty LCOV report")
percent = round(100 * hit / total; digits = 1)
color = percent >= 90 ? "#4c1" : percent >= 75 ? "#dfb317" : "#e05d44"

summary = "Line coverage: $percent% ($hit of $total lines)"
println(summary)
if haskey(ENV, "GITHUB_STEP_SUMMARY")
    open(ENV["GITHUB_STEP_SUMMARY"], "a") do io
        println(io, summary)
    end
end

write("coverage.svg", """
<svg xmlns="http://www.w3.org/2000/svg" width="116" height="20" role="img" aria-label="coverage: $percent%">
  <title>$summary</title>
  <rect width="116" height="20" rx="3" fill="#555"/>
  <rect x="65" width="51" height="20" rx="3" fill="$color"/>
  <path fill="$color" d="M65 0h3v20h-3z"/>
  <g fill="#fff" font-family="Verdana,DejaVu Sans,sans-serif" font-size="11" text-anchor="middle">
    <text x="32.5" y="14">coverage</text>
    <text x="90.5" y="14">$percent%</text>
  </g>
</svg>
""")
