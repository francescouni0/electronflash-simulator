// Optional authoring tool. The manual ships with a standalone SVG.
import { readFileSync, writeFileSync } from 'node:fs'
import { renderMermaidSVG } from '../build/diagrams/node_modules/beautiful-mermaid/dist/index.js'

const assets = new URL('../docs/assets/', import.meta.url)
const source = readFileSync(new URL('run.mmd', assets), 'utf8')
const svg = renderMermaidSVG(source, {
  bg: '#ffffff', fg: '#193448', accent: '#006c70', font: 'Arial'
})
// Use system fonts even when the viewer has internet access.
writeFileSync(new URL('run.svg', assets), svg.replace(/^.*@import url.*$/gm, '') + '\n')
