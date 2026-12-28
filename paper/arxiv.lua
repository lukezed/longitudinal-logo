-- Lets the arXiv format use the elements written for apaquarto: notes below tables and
-- figures (apa-note), an introduction without a heading, and lettered appendices (@apx-...).

local function note(text)
  local blocks = pandoc.read("*Note.* " .. text, "markdown").blocks
  local out = pandoc.Blocks({ pandoc.RawBlock("latex", "\\par\\vspace{3pt}\\begingroup\\raggedright\\footnotesize") })
  out:extend(blocks)
  out:insert(pandoc.RawBlock("latex", "\\par\\endgroup"))
  return out
end

local function figure(fig)
  local image, id = nil, fig.identifier
  fig:walk({ Image = function(i) image = i end })
  if not image then return nil end
  if id == "" then id = image.identifier end
  local text = image.attributes["apa-note"] or fig.attributes["apa-note"]
  if not text then return nil end
  local content = pandoc.Blocks({ pandoc.Plain({ pandoc.Image({}, image.src, "", { width = image.attributes.width }) }) })
  content:extend(note(text))
  content:insert(pandoc.Para(quarto.utils.as_inlines(fig.caption.long)))
  return pandoc.Div(content, { id = id })
end

local function no_page_break(raw)
  if raw.text:match("newpage") or raw.text:match("pagebreak") then return {} end
end

local function table_note(div)
  local text = div.attributes["apa-note"]
  if not text then return nil end
  div.attributes["apa-note"] = nil
  local caption = div.content:remove()
  div.content:extend(note(text))
  div.content:insert(caption)
  return div
end

local function appendix_reference(cite)
  local id = cite.citations[1].id
  if id:match("^apx%-") then return pandoc.RawInline("latex", "Appendix~\\ref{" .. id .. "}") end
end

local function headings(doc)
  local blocks = pandoc.Blocks({ pandoc.Header(1, "Introduction") })
  local in_appendix = false
  for _, b in ipairs(doc.blocks) do
    local appendix = b.t == "Header" and b.identifier:match("^apx%-")
    if appendix then blocks:insert(pandoc.RawBlock("latex", "\\clearpage")) end
    if appendix and not in_appendix then
      in_appendix = true
      blocks:insert(pandoc.RawBlock("latex", table.concat({
        "\\appendix",
        "\\let\\floattable\\table\\renewcommand{\\table}[1][]{\\floattable[!htbp]}", -- in place if there is room
        "\\let\\floatfigure\\figure\\renewcommand{\\figure}[1][]{\\floatfigure[!htbp]}",
        "\\counterwithin{table}{section}\\counterwithin{figure}{section}\\counterwithin{equation}{section}",
        "\\renewcommand{\\thetable}{\\thesection\\arabic{table}}",
        "\\renewcommand{\\thefigure}{\\thesection\\arabic{figure}}",
        "\\renewcommand{\\theequation}{\\thesection\\arabic{equation}}",
      }, "\n")))
    end
    blocks:insert(b)
  end
  doc.blocks = blocks
  return doc
end

return { { Figure = figure, Div = table_note, RawBlock = no_page_break }, { Cite = appendix_reference }, { Pandoc = headings } }
