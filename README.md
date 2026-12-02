# Public site — publish guide

This folder is a minimal public site for Bio Lab. It is kept separate from the private repo’s internal docs so that only the high-level page is public.

## Option A — separate public repo (recommended)

1. Create a new **public** GitHub repo, e.g. `BioLab-site`.
2. Upload `index.md` and `_config.yml` to the repo root.
3. In the repo: **Settings → Pages → Deploy from a branch → main / (root)**.
4. Your site appears at `https://<username>.github.io/BioLab-site/`.

## Option B — make this repo public

1. Make this repo public (only if you are comfortable exposing the non-gitignored files).
2. Move `site/index.md` and `site/_config.yml` to the repo root (or a `docs/` folder).
3. Enable **Settings → Pages**.

## Option C — free host with a custom subdomain

- Netlify / Vercel / Cloudflare Pages: free tier; point at the repo; get `biolab.netlify.app` etc.
- A custom domain (~$10/yr at Cloudflare Registrar) can be added later.

## What to edit

- `index.md`: add your contact, real preprint links (bioRxiv/OSF), and any selected work you want public.
- Do **not** add unpublished collaborator data, internal docs, or patient-level data.

## Note

The current Bio Lab repo is private. Free GitHub Pages only works on a public repo (or with GitHub Pro). Option A avoids making the private repo public.