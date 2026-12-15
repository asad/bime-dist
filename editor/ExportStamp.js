(function(global) {
    'use strict';
    /**
     * ExportStamp.js — provenance + tamper-evidence stamp for every BIME export.
     *
     * Copyright (c) 2026 BioInception PVT LTD, Cambridge, UK and Syed Asad Rahman.
     * Licensed under the Apache License, Version 2.0 - see LICENSE.txt
     *
     * Standing rule: every artefact exported from BIME
     * (SVG, PNG via the SVG path, PDF, MOL, SDF, RXN, SMILES) carries a
     * BIME provenance stamp so the source is identifiable and the
     * content can be checked for tampering.
     *
     * The stamp is twofold:
     *   1. A human-readable attribution: "BIME v<X.Y.Z> — BioInception
     *      Molecular Editor — © 2026 BioInception PVT LTD / Syed Asad
     *      Rahman".
     *   2. A SHA-384 fingerprint computed over the unstamped content
     *      (so re-stamping is idempotent — the hash never includes the
     *      stamp itself).
     *
     * Public-domain note (v2.0.66 standing rule): when this
     * code or the docs say BIME exports are "encrypted for public
     * domain", the meaning is **tamper-evident signed**, not
     * asymmetrically encrypted. Apache-2.0 artefacts must remain
     * readable by anyone — encrypting the bytes would contradict the
     * licence. What the stamp DOES provide is verifiable provenance
     * + integrity: the fingerprint is computed over the un-stamped
     * content, so a consumer can strip the stamp, recompute the
     * hash, and confirm both that (a) the artefact came from BIME,
     * (b) it has not been altered since stamping. That is a witness
     * — not a cipher. Confidentiality is NOT promised; attribution +
     * integrity ARE.
     *
     * True asymmetric signatures (Ed25519 / RSA) require a private
     * key held only by BioInception and live in a separate `.sig`
     * sidecar in any future release that wants them. The roadmap
     * tracks this as the v2.0.6x+ asymmetric-signature item.
     *
     * Format-specific stamp placement:
     *   SVG      — `<title>` + `<metadata>` block at the document head.
     *   MOL      — the header comment line (line 3): "BIME <version> |
     *              BioInception Labs | <algo>:<hash>". MDL formats have no
     *              comment syntax, so nothing is written before the header.
     *   SDF      — same as MOL (SDF is MOL + data fields).
     *   RXN      — V2000 RXN header lines 1-3 already carry the
     *              creator; we append BIME stamp to line 3.
     *   SMILES   — SMILES has no native comment syntax; the stamp is
     *              emitted on a separate line below the SMILES, prefixed
     *              with `# `, a common command-line comment convention.
     *              Consumers who want a pure SMILES string strip the
     *              `# ` lines.
     *   txt/log  — `# ` prefixed header at the top.
     *
     * Idempotency: `stampSvg`, `stampText` recognise an existing BIME
     * stamp and either pass through unchanged or refresh the version.
     *
     * Pure ES5, no DOM dependency at runtime — works equally inside
     * the workbench browser bundle and the bime CLI.
     */

    // Crypto.subtle is unavailable in sync paths in some browsers; the
    // CLI uses Node's `crypto` module. We expose a synchronous fallback
    // SHA-384 implementation only as a last resort because BIME does not
    // ship a 3rd-party SHA library and the spec implementation is
    // large. In normal operation the host (Node or browser) provides
    // a SHA-384 primitive via the platform.
    function defaultSha384(content) {
        // Browser path: window.crypto.subtle is async. We synthesise a
        // sync wrapper that uses Node's crypto when available; otherwise
        // we hand back a short FNV-like fingerprint as a tamper-evident
        // (but not collision-resistant) placeholder. This keeps the
        // stamp deterministic in every environment without bloating the
        // bundle with a SHA-384 polyfill. The stamp text always names
        // which fingerprint algorithm was used, so a consumer can verify.
        try {
            // Node path
            var nodeCrypto = (typeof module !== 'undefined' && module.exports) ?
                require('crypto') : null;
            if (nodeCrypto && nodeCrypto.createHash) {
                return {
                    algo: 'sha384',
                    hex: nodeCrypto.createHash('sha384').update(content).digest('hex')
                };
            }
        } catch (e) { /* fall through */ }
        // Browser fallback (only used when window.crypto.subtle is async-only):
        // FNV-1a 64-bit digest, hex-encoded. Documented in the stamp text
        // as "fnv1a64" so the consumer doesn't assume SHA-384.
        var h1 = 0x811c9dc5, h2 = 0xc9dc5118;
        for (var i = 0; i < content.length; i++) {
            var c = content.charCodeAt(i);
            h1 ^= c; h2 ^= c;
            h1 = (h1 * 16777619) >>> 0;
            h2 = (h2 * 1099511628211) % 0xFFFFFFFFFFFFFF;
        }
        return {
            algo: 'fnv1a64',
            hex: ('00000000' + h1.toString(16)).slice(-8) +
                 ('00000000' + h2.toString(16)).slice(-8)
        };
    }

    var COPYRIGHT_LINE = '(c) 2026 BioInception PVT LTD, Cambridge, UK / Syed Asad Rahman';
    var LICENSE_LINE   = 'Apache-2.0';
    var URL_LINE       = 'https://github.com/asad/bime-dist';

    // Read the current BIME version at stamp time so we don't have to
    // re-bake it on every release. Looks for the globals each editor
    // module attaches; falls back to '(dev)' if none are loaded.
    function currentVersion() {
        var g = (typeof globalThis !== 'undefined') ? globalThis :
                ((typeof window !== 'undefined') ? window : {});
        if (g.RDT && g.RDT.version) { return g.RDT.version; }
        if (g.AtomTrace && g.AtomTrace.version) { return g.AtomTrace.version; }
        if (g.ToolbarPrefs && g.ToolbarPrefs.version) { return g.ToolbarPrefs.version; }
        return '(dev)';
    }

    function isoTimestamp() {
        try { return new Date().toISOString(); }
        catch (e) { return '0000-00-00T00:00:00Z'; }
    }

    /**
     * Build the canonical stamp record. Pure data; callers format it
     * per output medium.
     *
     * `opts.now` (ISO string) and `opts.version` let tests pin the
     * stamp to a deterministic value.
     */
    function stampRecord(content, opts) {
        opts = opts || {};
        var version = opts.version || currentVersion();
        var hashFn = opts.hashFn || defaultSha384;
        var sig = hashFn(String(content == null ? '' : content));
        return {
            project: 'BIME',
            version: version,
            copyright: COPYRIGHT_LINE,
            license: LICENSE_LINE,
            url: URL_LINE,
            generatedAt: opts.now || isoTimestamp(),
            algo: sig.algo,
            hash: sig.hex
        };
    }

    // -----------------------------------------------------------------------
    // Format-specific stampers.
    // -----------------------------------------------------------------------

    /**
     * Inject a `<title>` + `<metadata>` block into the SVG document
     * head, immediately after the opening `<svg>` tag. Idempotent —
     * an existing `<metadata id="bime-stamp">` block is replaced.
     *
     * If the SVG already has a `<title>` we LEAVE IT, and append our
     * metadata as a sibling. This preserves user-authored titles
     * (e.g. molecule names) while still embedding provenance.
     */
    function stampSvg(svgString, opts) {
        if (!svgString || typeof svgString !== 'string') { return svgString; }
        // Take off any earlier stamp first, so re-stamping never stacks and the
        // fingerprint always covers the unstamped drawing.
        var stripped = unstampSvg(svgString);
        var rec = stampRecord(stripped, opts);
        var metaXml =
            '<metadata id="bime-stamp">' +
                '<bime:provenance xmlns:bime="https://github.com/asad/bime-dist#">' +
                    '<bime:project>BIME</bime:project>' +
                    '<bime:version>' + xmlEscape(rec.version) + '</bime:version>' +
                    '<bime:generatedAt>' + xmlEscape(rec.generatedAt) + '</bime:generatedAt>' +
                    '<bime:fingerprint algo="' + xmlEscape(rec.algo) + '">' +
                        xmlEscape(rec.hash) +
                    '</bime:fingerprint>' +
                    '<bime:copyright>' + xmlEscape(rec.copyright) + '</bime:copyright>' +
                    '<bime:license>' + xmlEscape(rec.license) + '</bime:license>' +
                    '<bime:url>' + xmlEscape(rec.url) + '</bime:url>' +
                '</bime:provenance>' +
            '</metadata>';
        var openTagMatch = stripped.match(/<svg\b[^>]*>/);
        if (!openTagMatch) { return svgString; }
        var insertAt = openTagMatch.index + openTagMatch[0].length;
        if (opts && opts.watermark === false) {
            return stripped.substring(0, insertAt) + metaXml + stripped.substring(insertAt);
        }
        // The mark: a footer band added below the drawing (never over it) with the
        // BioInception logo, "BioInception Labs | BIME" and the fingerprint, and the
        // logo, faint, behind the drawing.
        var mark = renderBimeWatermark(stripped, rec.hash);
        var tag = openTagMatch[0];
        if (mark.rootTag) { tag = mark.rootTag; }
        var body = stripped.substring(insertAt);
        var at = behindAt(body, mark.box);
        body = body.substring(0, at) + mark.behind + body.substring(at);
        body = body.replace(/<\/svg>\s*$/, mark.band + '</svg>');
        return stripped.substring(0, openTagMatch.index) + tag + metaXml + mark.defs + body;
    }

    /**
     * Where the faint logo goes: after a leading <title>/<desc>/<metadata> and after a
     * background rectangle that fills the drawing, so the logo is drawn above the
     * background and below everything else.
     */
    function behindAt(body, box) {
        var lead = /^(?:\s*<(title|desc|metadata)\b[^>]*>[\s\S]*?<\/\1>)*/.exec(body)[0].length;
        var bg = /^\s*<rect\b([^>]*)\/?>(?:\s*<\/rect>)?/.exec(body.substring(lead));
        if (!bg || !box) { return lead; }
        function attr(name) {
            var m = new RegExp('\\s' + name + '="([^"]*)"').exec(bg[1]);
            return m ? m[1] : null;
        }
        function covers(value, size) { return value === '100%' || (value !== null && parseFloat(value) >= size - 0.5); }
        var fill = attr('fill');
        var full = covers(attr('width'), box[2]) && covers(attr('height'), box[3]) &&
            (attr('x') === null || parseFloat(attr('x')) <= box[0]) &&
            (attr('y') === null || parseFloat(attr('y')) <= box[1]) && fill !== null && fill !== 'none';
        return full ? lead + bg[0].length : lead;
    }

    /**
     * The SVG as it was before stampSvg: metadata, mark and footer removed and the
     * original viewBox and height put back. Earlier stamps (the corner wordmark)
     * are removed too.
     */
    function unstampSvg(svgString) {
        var out = svgString
            .replace(/<metadata id="bime-stamp">[\s\S]*?<\/metadata>/g, '')
            .replace(/<defs class="bime-watermark-defs">[\s\S]*?<\/defs>/g, '')
            .replace(/<g class="bime-watermark-logo"[^>]*>[\s\S]*?<\/g>/g, '')
            // The corner wordmark of 2.0.65-3.0.3 nests a <g>; take it whole.
            .replace(/<g class="bime-watermark" opacity="0\.55"[\s\S]*?>BIME<\/text><\/g>/g, '');
        var band = /<g class="bime-watermark" data-bime-viewbox="([^"]*)" data-bime-height="([^"]*)"[^>]*>[\s\S]*?<\/g>/
            .exec(out);
        if (band) {
            out = out.replace(band[0], '');
            out = out.replace(/<svg\b[^>]*>/, function (tag) {
                tag = tag.replace(/\sviewBox="[^"]*"/, ' viewBox="' + band[1] + '"');
                if (band[2]) { tag = tag.replace(/\sheight="[^"]*"/, ' height="' + band[2] + '"'); }
                return tag.replace(/\sxmlns:xlink="http:\/\/www\.w3\.org\/1999\/xlink"(?=[^>]*data-bime-xlink)/, '')
                          .replace(/\sdata-bime-xlink="1"/, '');
            });
        }
        return out;
    }

    function xmlEscape(s) {
        return String(s == null ? '' : s)
            .replace(/&/g, '&amp;').replace(/</g, '&lt;').replace(/>/g, '&gt;')
            .replace(/"/g, '&quot;').replace(/'/g, '&apos;');
    }

    // The BioInception logo, 160 pixels square, as a 64-colour PNG.
    var LOGO_PNG =
        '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' +
        'AAAASUVORK5CYII=';
    var FONT = "'Helvetica Neue', Helvetica, Arial, sans-serif";
    var MONO = "'SF Mono', Menlo, Consolas, 'Liberation Mono', monospace";

    function fmt(n) { return (Math.round(n * 100) / 100).toString(); }

    /**
     * The mark's parts for an unstamped SVG: `defs` (the logo symbol), `behind`
     * (the faint logo, drawn first), `band` (the footer) and `rootTag` (the opening
     * tag with the viewBox and height grown by the band). Without a usable viewBox
     * only a footer-free faint logo is returned.
     */
    function renderBimeWatermark(svgString, hash) {
        var root = /<svg\b[^>]*>/.exec(svgString || '');
        var vb = root ? /\sviewBox="([^"]+)"/.exec(root[0]) : null;
        var parts = vb ? vb[1].trim().split(/[\s,]+/).map(parseFloat) : [];
        var id = 'bime-logo-' + String(hash || '0').slice(0, 10);
        var defs = '<defs class="bime-watermark-defs"><symbol id="' + id + '" viewBox="0 0 160 160">' +
            '<image width="160" height="160" href="data:image/png;base64,' + LOGO_PNG + '" ' +
            'xlink:href="data:image/png;base64,' + LOGO_PNG + '"/></symbol></defs>';
        if (parts.length !== 4 || !parts.every(isFinite) || parts[2] <= 0 || parts[3] <= 0) {
            return { defs: '', behind: '', band: '', rootTag: null, box: null };
        }
        var left = parts[0], top = parts[1], width = parts[2], height = parts[3];
        var s = Math.max(0.8, Math.min(1.6, width / 640));
        var bandH = Math.round(24 * s * 100) / 100;
        var size = 0.78 * Math.min(width, height);
        var behind = '<g class="bime-watermark-logo" opacity="0.07" pointer-events="none">' +
            '<use href="#' + id + '" xlink:href="#' + id + '" x="' + fmt(left + (width - size) / 2) + '" y="' +
            fmt(top + (height - size) / 2) + '" width="' + fmt(size) + '" height="' + fmt(size) + '"/></g>';
        var code = String(hash || '').toUpperCase().slice(0, 12);
        code = code.slice(0, 4) + '-' + code.slice(4, 8) + '-' + code.slice(8, 12);
        var pad = 10 * s, y0 = top + height, base = y0 + bandH / 2 + 3 * s, mark = 11 * s;
        var right = left + width - pad;
        var nameWidth = 26 * 0.56 * 8.4 * s + mark + 5 * s;
        var codeWidth = (14 * 0.62 * 7.6 + 11 * 0.6 * 6.2 + 5) * s;
        var showCode = nameWidth + codeWidth + 2 * pad <= width;
        var band = '<g class="bime-watermark" data-bime-viewbox="' + vb[1] + '" data-bime-height="' +
            ((/\sheight="([^"]*)"/.exec(root[0]) || [])[1] || '') + '" font-family="' + FONT + '" pointer-events="none">' +
            '<rect x="' + fmt(left) + '" y="' + fmt(y0) + '" width="' + fmt(width) + '" height="' + fmt(bandH) +
            '" fill="#FFFFFF"/>' +
            '<line x1="' + fmt(left + pad) + '" y1="' + fmt(y0 + 0.5) + '" x2="' + fmt(right) + '" y2="' +
            fmt(y0 + 0.5) + '" stroke="#DCE3EA" stroke-width="0.6"/>' +
            '<use href="#' + id + '" xlink:href="#' + id + '" x="' + fmt(left + pad) + '" y="' +
            fmt(y0 + (bandH - mark) / 2 + 0.4) + '" width="' + fmt(mark) + '" height="' + fmt(mark) + '"/>' +
            '<text x="' + fmt(left + pad + mark + 5 * s) + '" y="' + fmt(base) + '" font-size="' + fmt(8.4 * s) +
            '" fill="#0F172A" font-weight="600" letter-spacing="0.1">BioInception Labs' +
            '<tspan fill="#A3AEBB" font-weight="400" dx="' + fmt(4 * s) + '">|</tspan>' +
            '<tspan fill="#475569" font-weight="500" dx="' + fmt(4 * s) + '">BIME</tspan></text>' +
            (showCode && code.length === 14 ?
                '<text x="' + fmt(right) + '" y="' + fmt(base) + '" text-anchor="end" font-size="' + fmt(7.6 * s) + '">' +
                '<tspan fill="#94A3B8" font-size="' + fmt(6.2 * s) + '" font-weight="600" letter-spacing="0.8">' +
                'FINGERPRINT</tspan><tspan fill="#1E293B" font-family="' + MONO + '" font-weight="600" dx="' +
                fmt(4 * s) + '">' + code + '</tspan></text>' : '') +
            '</g>';
        var tag = root[0].replace(vb[0], ' viewBox="' + fmt(left) + ' ' + fmt(top) + ' ' + fmt(width) + ' ' +
            fmt(height + bandH) + '"');
        var h = /\sheight="([0-9.]+)(px)?"/.exec(tag);
        if (h) {
            tag = tag.replace(h[0], ' height="' + fmt(parseFloat(h[1]) * (height + bandH) / height) + (h[2] || '') + '"');
        }
        if (tag.indexOf('xmlns:xlink') === -1) {
            tag = tag.replace(/\s*\/?>$/, ' xmlns:xlink="http://www.w3.org/1999/xlink" data-bime-xlink="1">');
        }
        return { defs: defs, behind: behind, band: band, rootTag: tag, box: [left, top, width, height] };
    }

    function unstampSmiles(text) {
        return text.replace(/\r?\n# BIME-STAMP-BEGIN\r?\n(?:#[^\r\n]*\r?\n)*# BIME-STAMP-END\s*$/, '');
    }

    /**
     * Wrap a text artefact (MOL / SDF / RXN / SMILES / generic) with a
     * BIME stamp comment block. Idempotent — an existing leading stamp
     * is replaced with the current one.
     */
    function stampText(format, content, opts) {
        if (content == null) { content = ''; }
        var raw = String(content);
        // Strip any previous BIME stamp block so re-stamping is idempotent.
        // The block is delimited by `# BIME-STAMP-BEGIN` / `# BIME-STAMP-END`.
        var stripped = raw.replace(/^# BIME-STAMP-BEGIN\r?\n(?:#[^\r\n]*\r?\n)*?# BIME-STAMP-END(?:\r?\n|$)/, '');
        var fmt = String(format || '').toLowerCase();
        if (fmt === 'smiles' || fmt === 'smi') stripped = unstampSmiles(stripped).trimEnd();
        // MOL, SDF, RXN and RGfile have no comment syntax: lines before the
        // header make the file unreadable to other software (a standard
        // reader reports "$RXN header not found"). Their header has a comment line for
        // exactly this, so the stamp goes there and the file stays valid.
        var slot = headerCommentLine(stripped, fmt);
        if (slot) {
            var lines = slot.lines;
            var own = lines[slot.index].replace(STAMP_LINE, '').replace(/\s*\|\s*$/, '');
            lines[slot.index] = own;
            var unstamped = lines.join('\n');
            // The hash covers the file with its comment line as it was before
            // stamping, so a consumer can blank the stamp and re-derive it.
            var r = stampRecord(unstamped, opts);
            var mark = 'BIME ' + r.version + ' | BioInception Labs | ' + r.algo + ':' + r.hash.slice(0, 16);
            if (!own.trim()) {
                lines[slot.index] = mark;
            } else if (own.length + 3 + mark.length <= 80) {
                lines[slot.index] = own + ' | ' + mark;
            }  // else: keep the file's own comment; its program line still names its source
            return lines.join('\n');
        }
        // The hash is computed over the un-stamped content so consumers
        // can re-derive it after stripping the stamp.
        var rec = stampRecord(stripped, opts);
        var stampLines = [
            '# BIME-STAMP-BEGIN',
            '# Project:     ' + rec.project,
            '# Version:     ' + rec.version,
            '# Generated:   ' + rec.generatedAt,
            '# ' + rec.algo + ':   ' + rec.hash,
            '# Copyright:   ' + rec.copyright,
            '# License:     ' + rec.license,
            '# URL:         ' + rec.url,
            '# BIME-STAMP-END'
        ];
        // SMILES: the stamp goes AFTER, so the first line is still a clean SMILES string.
        if (fmt === 'smiles' || fmt === 'smi') {
            return stripped.replace(/\s*$/, '') + '\n' + stampLines.join('\n') + '\n';
        }
        // Plain text, logs and anything that is not a molfile: leading comment block.
        return stampLines.join('\n') + '\n' + stripped;
    }

    // The stamp as written on a molfile comment line (optionally after the file's own comment).
    var STAMP_LINE = /(?:\s*\|\s*)?BIME \S+ \| BioInception Labs \| [a-z0-9]+:[0-9a-f]+\s*$/;

    /**
     * The header comment line of a MOL/SDF (line 3), RXN (line 4) or RGfile
     * ($HDR block line 3), as {lines, index}; null when the text is not one.
     */
    function headerCommentLine(text, fmt) {
        var lines = text.replace(/\r\n/g, '\n').split('\n');
        if (/^\$RXN\b/.test(lines[0] || '')) {
            return lines.length > 4 ? { lines: lines, index: 3 } : null;
        }
        if (/^\$MDL\b/.test(lines[0] || '')) {
            for (var i = 0; i < lines.length; i++) {
                if (lines[i].trim() === '$HDR') { return lines.length > i + 3 ? { lines: lines, index: i + 3 } : null; }
            }
            return null;
        }
        if ((fmt === 'mol' || fmt === 'sdf' || fmt === 'mdl') && lines.length > 3 &&
            /V[23]000\s*$/.test(lines[3])) {
            return { lines: lines, index: 2 };
        }
        return null;
    }

    /**
     * Extract a BIME stamp record from a previously-stamped artefact.
     * Returns `null` if no stamp is present. Useful for consumers that
     * want to verify provenance without re-running the hash themselves.
     */
    function extractStamp(content) {
        if (!content) { return null; }
        var raw = String(content);
        // SVG metadata block:
        var svgMatch = raw.match(
            /<metadata id="bime-stamp">[\s\S]*?<bime:version>([^<]+)<\/bime:version>[\s\S]*?<bime:fingerprint algo="([^"]+)">([^<]+)<\/bime:fingerprint>[\s\S]*?<\/metadata>/
        );
        if (svgMatch) {
            return { medium: 'svg', version: svgMatch[1], algo: svgMatch[2], hash: svgMatch[3] };
        }
        // Molfile comment line (MOL, SDF, RXN, RGfile):
        var lineMatch = raw.match(/BIME (\S+) \| BioInception Labs \| ([a-z0-9]+):([0-9a-f]+)\s*$/m);
        if (lineMatch) {
            return { medium: 'text', version: lineMatch[1], algo: lineMatch[2], hash: lineMatch[3] };
        }
        // Text comment block:
        var textMatch = raw.match(
            /# BIME-STAMP-BEGIN[\s\S]*?# Version:\s*(\S+)[\s\S]*?# (\S+):\s*([0-9a-f]+)[\s\S]*?# BIME-STAMP-END/
        );
        if (textMatch) {
            return { medium: 'text', version: textMatch[1], algo: textMatch[2], hash: textMatch[3] };
        }
        return null;
    }

    var ExportStamp = {
        stampRecord:   stampRecord,
        stampSvg:      stampSvg,
        unstampSvg:    unstampSvg,
        stampText:     stampText,
        unstampSmiles: unstampSmiles,
        extractStamp:  extractStamp,
        // Exposed for tests + power callers.
        _defaultSha384:    defaultSha384,
        _renderWatermark:  renderBimeWatermark,
        _xmlEscape:        xmlEscape,
        version:       '3.0.4'
    };

    if (typeof module !== 'undefined' && module.exports) {
        module.exports = ExportStamp;
    }
    if (global) { global.ExportStamp = ExportStamp; }
})(typeof window !== 'undefined' ? window : (typeof global !== 'undefined' ? global : this));
