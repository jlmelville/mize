# Composing optimizers with mize

Suppose you’re using L-BFGS and you take exception to the direction it
wants to go in on the second iteration. You have a better idea. On the
third iteration L-BFGS can have its job back.

If you’ve written an objective function and its gradient in R and you’d
like to experiment with how an optimizer chooses a direction, this
article is for you. We’ll supply a direction to
[`mize_step()`](https://jlmelville.github.io/mize/dev/reference/mize_step.md)
and let `mize` do the line search. The interesting question is what the
optimizer ought to remember about a step somebody else took.

On [Wood’s function](#wood) we’ll try two directions from the same point
and see what happens when we let L-BFGS use the results of either step.
Then we’ll put together enough of Hager and Zhang’s
[L-CG_DESCENT](https://people.clas.ufl.edu/hager/files/lcg.pdf) to
[interrupt conjugate gradient](#plane) (CG), run L-BFGS in a plane and
take a preconditioned step back out.

You’ll need [the development version of
mize](https://github.com/jlmelville/mize), which you can install with
`pak::pak("jlmelville/mize")`. You can run the examples in order,
including the sections marked **Code**, or download the lot in one go.

[Download the R
script](data:text/plain;base64,IyBsb2FkCmxpYnJhcnkobWl6ZSkKCiMgd29vZAp3b29kIDwtIGxpc3QoCiAgZm4gPSBmdW5jdGlvbih4KSB7CiAgICBhIDwtIDEwICogKHhbMl0gLSB4WzFdXjIpCiAgICBiIDwtIDEgLSB4WzFdCiAgICByIDwtIHNxcnQoOTApICogKHhbNF0gLSB4WzNdXjIpCiAgICBkIDwtIDEgLSB4WzNdCiAgICBlIDwtIHNxcnQoMTApICogKHhbMl0gKyB4WzRdIC0gMikKICAgIGYgPC0gKHhbMl0gLSB4WzRdKSAvIHNxcnQoMTApCiAgICBhICogYSArIGIgKiBiICsgciAqIHIgKyBkICogZCArIGUgKiBlICsgZiAqIGYKICB9LAogIGdyID0gZnVuY3Rpb24oeCkgewogICAgdSA8LSB4WzFdXjIKICAgIHYgPC0geFszXV4yCiAgICBjKAogICAgICA0MDAgKiAodSAqIHhbMV0pICsgKDIgLSA0MDAgKiB4WzJdKSAqIHhbMV0gLSAyLAogICAgICAoMTEwMSAqIHhbMl0gLSAxMDAwICogdSArIDk5ICogeFs0XSAtIDIwMCkgKiAwLjIsCiAgICAgIDM2MCAqICh2ICogeFszXSkgKyAoMiAtIDM2MCAqIHhbNF0pICogeFszXSAtIDIsCiAgICAgICgxMDAxICogeFs0XSAtIDkwMCAqIHYgKyA5OSAqIHhbMl0gLSAyMDApICogMC4yCiAgICApCiAgfQopCgojIGJlZ2luCmJlZ2luIDwtIGZ1bmN0aW9uKHgsIGZnLCBtZXRob2QsIC4uLikgewogIG9wdCA8LSBtYWtlX21pemUoCiAgICBtZXRob2QsCiAgICBwYXIgPSB4LAogICAgZmcgPSBmZywKICAgIGxpbmVfc2VhcmNoID0gIkhaIiwKICAgIGMyID0gMC4xLAogICAgdHJ5X25ld3Rvbl9zdGVwID0gRkFMU0UsCiAgICBtYXhfaXRlciA9IDIwMCwKICAgIC4uLgogICkKICBpbmZvIDwtIG1pemVfc3RlcF9zdW1tYXJ5KG9wdCwgeCwgZmcsIGNhbGNfZ3IgPSBUUlVFKQogIHN0b3BpZm5vdCghaW5mbyRvcHQkaXNfdGVybWluYXRlZCkKICBsaXN0KHBhciA9IHgsIGcgPSBpbmZvJGcsIG9wdCA9IGNoZWNrX21pemVfY29udmVyZ2VuY2UoaW5mbykpCn0KCiMgdGFrZQp0YWtlIDwtIGZ1bmN0aW9uKHosIGZnLCBkID0gTlVMTCkgewogIGEgPC0gbWl6ZV9zdGVwKHokb3B0LCB6JHBhciwgZmcsIGRpcmVjdGlvbiA9IGQpCiAgaWYgKGEkb3B0JGlzX3Rlcm1pbmF0ZWQpIHsKICAgIHN0b3AoYSRvcHQkbWVzc2FnZSkKICB9CiAgaW5mbyA8LSBtaXplX3N0ZXBfc3VtbWFyeShhJG9wdCwgYSRwYXIsIGZnLCB6JHBhcikKICBzdG9waWZub3QoCiAgICAhaW5mbyRvcHQkaXNfdGVybWluYXRlZCwKICAgIGlkZW50aWNhbChpbmZvJGxzX291dGNvbWUsICJ3b2xmZSIpLAogICAgIWlzLm51bGwoYSRnKSwKICAgICFpcy5udWxsKGEkZikKICApCiAgYSRvcHQgPC0gY2hlY2tfbWl6ZV9jb252ZXJnZW5jZShpbmZvKQogIGEkaXRlciA8LSBpbmZvJGl0ZXIKICBhJGFscGhhIDwtIGluZm8kYWxwaGEKICBhCn0KCiMgZmlyc3QKeDAgPC0gYygtMywgLTEsIC0zLCAtMSkKejAgPC0gYmVnaW4oeDAsIHdvb2QsICJTRCIsIGdpbmZfdG9sID0gMWUtNikKb25lIDwtIHRha2UoejAsIHdvb2QpCm9uZSRwYXIKCiMgcGFpcgpwIDwtIC16MCRnCnMgPC0gb25lJGFscGhhICogcAp5IDwtIG9uZSRnIC0gejAkZwpIIDwtIGxiZmdzX29wZXJhdG9yKGNiaW5kKHMpLCBjYmluZCh5KSkKCiMgZGlyZWN0LXNlY29uZAp0d28gPC0gbWl6ZV9zdGVwKG9uZSRvcHQsIG9uZSRwYXIsIHdvb2QsIGRpcmVjdGlvbiA9IC1IKG9uZSRnKSkKdHdvJHBhcgoKIyBocy1wbHVzCmhzX3BsdXMgPC0gZnVuY3Rpb24oaCwgcCwgeSkgewogIGJldGEgPC0gbWF4KDAsIHN1bSh5ICogaCkgLyAoc3VtKHAgKiB5KSArIC5NYWNoaW5lJGRvdWJsZS5lcHMpKQogIC1oICsgYmV0YSAqIHAKfQoKZCA8LSBoc19wbHVzKEgob25lJGcpLCBwLCB5KQpvdGhlciA8LSBtaXplX3N0ZXAob25lJG9wdCwgb25lJHBhciwgd29vZCwgZGlyZWN0aW9uID0gZCkKb3RoZXIkcGFyCgojIHR3by1yZXN1bHRzCnNjb3JlIDwtIGZ1bmN0aW9uKHopIGMobG9zcyA9IHokZiwgY2FsbHMgPSB6JG5mICsgeiRuZykKcmJpbmQoZmlyc3QgPSBzY29yZShvbmUpLCAiTC1CRkdTIiA9IHNjb3JlKHR3byksICJIUysiID0gc2NvcmUob3RoZXIpKQoKIyBoaXN0b3J5CmtlZXAgPC0gZnVuY3Rpb24oTSwgdiwgbSkgewogIE0gPC0gY2JpbmQoTSwgdiwgZGVwYXJzZS5sZXZlbCA9IDApCiAgTVssIHRhaWwoc2VxX2xlbihuY29sKE0pKSwgbSksIGRyb3AgPSBGQUxTRV0KfQoKd29vZF9zdGVwIDwtIGZ1bmN0aW9uKHosIGNvcnJlY3QpIHsKICBIIDwtIGxiZmdzX29wZXJhdG9yKHokUywgeiRZKQogIGggPC0gSCh6JGcpCiAgZCA8LSBpZiAoY29ycmVjdCkgaHNfcGx1cyhoLCB6JGQsIHokWVssIG5jb2woeiRZKV0pIGVsc2UgLWgKICBhIDwtIHRha2Uoeiwgd29vZCwgZCkKICBhJGQgPC0gZAogIGEkUyA8LSBrZWVwKHokUywgYSRhbHBoYSAqIGQsIDUpCiAgYSRZIDwtIGtlZXAoeiRZLCBhJGcgLSB6JGcsIDUpCiAgYQp9CgojIGZvbGxvdwpmb2xsb3cgPC0gZnVuY3Rpb24oeiwgbmV4dF9zdGVwKSB7CiAgcGF0aCA8LSBsaXN0KHopCiAgd2hpbGUgKCF6JG9wdCRpc190ZXJtaW5hdGVkKSB7CiAgICB6IDwtIG5leHRfc3RlcCh6KQogICAgcGF0aFtbbGVuZ3RoKHBhdGgpICsgMV1dIDwtIHoKICB9CiAgc3RvcGlmbm90KHokb3B0JGNvbnZlcmdlZCkKICBwYXRoCn0KCmJpbGwgPC0gZnVuY3Rpb24ocGF0aCkgewogIHogPC0gcGF0aFtbbGVuZ3RoKHBhdGgpXV0KICBjKHN0ZXBzID0geiRpdGVyLCBmbiA9IHokbmYsIGdyID0geiRuZywgdG90YWwgPSB6JG5mICsgeiRuZykKfQoKIyB3b29kLXJlc3VsdHMKb25lJGQgPC0gcApvbmUkUyA8LSBjYmluZChzKQpvbmUkWSA8LSBjYmluZCh5KQoKd29vZF9ydW4gPC0gZnVuY3Rpb24oY29ycmVjdCkgewogIGZvbGxvdyhvbmUsIGZ1bmN0aW9uKHopIHdvb2Rfc3RlcCh6LCBjb3JyZWN0KHokaXRlciArIDEpKSkKfQoKZGlyZWN0IDwtIHdvb2RfcnVuKGZ1bmN0aW9uKGkpIEZBTFNFKQpvbmNlIDwtIHdvb2RfcnVuKGZ1bmN0aW9uKGkpIGkgPT0gMikKYWx3YXlzIDwtIHdvb2RfcnVuKGZ1bmN0aW9uKGkpIFRSVUUpCgpyYmluZCgKICAiTC1CRkdTIiA9IGJpbGwoZGlyZWN0KSwKICAiSFMrIG9uY2UiID0gYmlsbChvbmNlKSwKICAiSFMrIHRocm91Z2hvdXQiID0gYmlsbChhbHdheXMpCikKCiMgd29vZC1wYXRoCndvb2RfcGxvdCA8LSBmdW5jdGlvbihkaXJlY3QsIG9uY2UpIHsKICB4eSA8LSBmdW5jdGlvbihwYXRoKSB7CiAgICB0KHZhcHBseShwYXRoLCBmdW5jdGlvbih6KSB6JHBhcltjKDEsIDMpXSwgbnVtZXJpYygyKSkpCiAgfQogIGEgPC0geHkoZGlyZWN0KQogIGIgPC0geHkob25jZSkKICBibHVlIDwtICIjMDc1OTg5IgogIHJlZCA8LSAiI0FENDUxMCIKICBpbmsgPC0gIiMyMDM2NDAiCiAgb2xkIDwtIHBhcigKICAgIG1hciA9IGMoMy4xLCAzLjI1LCAwLjUsIDAuNTUpLAogICAgbWdwID0gYygxLjgsIDAuNDUsIDApLAogICAgdGNsID0gLTAuMiwKICAgIGxhcyA9IDEsCiAgICBjb2wuYXhpcyA9IGluaywKICAgIGNvbC5sYWIgPSBpbmssCiAgICBmZyA9IGluaywKICAgIGZhbWlseSA9ICJzYW5zIiwKICAgIGNleCA9IDEuMTQKICApCiAgb24uZXhpdChwYXIob2xkKSkKICBwbG90KAogICAgTkEsCiAgICB4bGltID0gYygtMS42LCAxLjMzKSwKICAgIHlsaW0gPSBjKC0wLjM5LCAxLjU5KSwKICAgIHhsYWIgPSBleHByZXNzaW9uKHhbMV0pLAogICAgeWxhYiA9IGV4cHJlc3Npb24oeFszXSksCiAgICBidHkgPSAibiIsCiAgICBheGVzID0gRkFMU0UsCiAgICB4YXhzID0gImkiLAogICAgeWF4cyA9ICJpIgogICkKICBhYmxpbmUoaCA9IHNlcSgwLCAxLjUsIDAuNSksIHYgPSBzZXEoLTEuNSwgMSwgMC41KSwgY29sID0gIiNFMUU4RUMiKQogIGFibGluZShoID0gMCwgdiA9IDAsIGNvbCA9ICIjQjJDM0NBIikKICBheGlzKDEsIGF0ID0gc2VxKC0xLjUsIDEsIDAuNSksIGNvbCA9ICIjODE5NDlCIikKICBheGlzKDIsIGF0ID0gc2VxKDAsIDEuNSwgMC41KSwgY29sID0gIiM4MTk0OUIiKQogIGxpbmVzKGEsIGNvbCA9IGJsdWUsIGx3ZCA9IDIuNCkKICBwb2ludHMoYSwgcGNoID0gMjEsIGJnID0gIndoaXRlIiwgY29sID0gYmx1ZSwgY2V4ID0gMC42OSwgbHdkID0gMS40KQogIGxpbmVzKGIsIGNvbCA9IHJlZCwgbHdkID0gMi40KQogIHBvaW50cyhiLCBwY2ggPSAyMiwgYmcgPSByZWQsIGNvbCA9IHJlZCwgY2V4ID0gMC42NCkKICBwb2ludHMoYVsxLCAxXSwgYVsxLCAyXSwgcGNoID0gMTksIGNleCA9IDEuMSwgY29sID0gaW5rKQogIHBvaW50cygxLCAxLCBwY2ggPSAyMywgY2V4ID0gMS4zNSwgYmcgPSAid2hpdGUiLCBjb2wgPSBpbmssIGx3ZCA9IDIpCiAgdGV4dCgwLjc4LCAwLjI3LCAiU3RlcCAxIiwgcG9zID0gNCwgb2Zmc2V0ID0gMCwgY29sID0gaW5rKQogIHRleHQoMC45NywgMC44NSwgIk1pbmltdW0iLCBjb2wgPSBpbmspCiAgdGV4dCgtMS4wNywgLTAuMjY1LCAiU3RlcCAyIiwgY29sID0gYmx1ZSkKICB0ZXh0KDAuMTYsIDAuNjMsICJTdGVwIDIiLCBwb3MgPSAyLCBvZmZzZXQgPSAwLCBjb2wgPSByZWQpCiAgdGV4dCgtMS4xOCwgMS4zNCwgIkwtQkZHUyIsIGNvbCA9IGJsdWUsIGZvbnQgPSAyKQogIHRleHQoMC4wMiwgMS4wMiwgIkhTKyBvbmNlIiwgY29sID0gcmVkLCBmb250ID0gMikKfQp3b29kX3Bsb3QoZGlyZWN0LCBvbmNlKQoKIyBuYXRpdmUKbmF0aXZlIDwtIGZ1bmN0aW9uKG1ldGhvZCwgLi4uKSB7CiAgeiA8LSBiZWdpbih4MCwgd29vZCwgbWV0aG9kLCBnaW5mX3RvbCA9IDFlLTYsIG1lbW9yeSA9IDUsIC4uLikKICBmb2xsb3codGFrZSh6LCB3b29kKSwgZnVuY3Rpb24oeikgdGFrZSh6LCB3b29kKSkKfQoKb2JzZXJ2YXRpb25zIDwtIGZ1bmN0aW9uKHBhdGgpIHsKICBmaWVsZHMgPC0gYygicGFyIiwgImciLCAiZiIsICJhbHBoYSIsICJuZiIsICJuZyIpCiAgbGFwcGx5KHBhdGgsIGZ1bmN0aW9uKHopIHpbZmllbGRzXSkKfQoKbGIgPC0gbmF0aXZlKCJMLUJGR1MiKQpocyA8LSBuYXRpdmUoIkNHIiwgY2dfdXBkYXRlID0gIkhTKyIsIHByZWNvbmRpdGlvbmVyID0gIkwtQkZHUyIpCmlkZW50aWNhbChvYnNlcnZhdGlvbnMoZGlyZWN0KSwgb2JzZXJ2YXRpb25zKGxiKSkKaWRlbnRpY2FsKG9ic2VydmF0aW9ucyhhbHdheXMpLCBvYnNlcnZhdGlvbnMoaHMpKQoKIyB3aGljaC1zdGVwCmNoYW5nZV9vbmUgPC0gZnVuY3Rpb24oaykgewogIHBhdGggPC0gd29vZF9ydW4oZnVuY3Rpb24oaSkgaSA9PSBrKQogIGMoCiAgICBjaGFuZ2VkID0gIWlkZW50aWNhbChwYXRoW1trXV0kZCwgZGlyZWN0W1trXV0kZCksCiAgICB3b3JrID0gYmlsbChwYXRoKVtbInRvdGFsIl1dCiAgKQp9CgpleHBlcmltZW50IDwtIHNhcHBseSgyOjcsIGNoYW5nZV9vbmUpCmNvbG5hbWVzKGV4cGVyaW1lbnQpIDwtIDI6NwpleHBlcmltZW50CgojIHByb2JsZW1zCnByb2JsZW0gPC0gZnVuY3Rpb24oaykgewogIHcgPC0gYygxLCAxMCwgMTAwKQogIGxpc3QoCiAgICBmbiA9IGZ1bmN0aW9uKHgpIHN1bSh3ICogeF4yKSAvIDIgKyBrICogeFsyXV40IC8gNCwKICAgIGdyID0gZnVuY3Rpb24oeCkgdyAqIHggKyBjKDAsIGsgKiB4WzJdXjMsIDApCiAgKQp9CgpxdWFkIDwtIHByb2JsZW0oMCkKcXVhcnRpYyA8LSBwcm9ibGVtKDEpCgojIGVudHJ5CmVudHJ5IDwtIGZ1bmN0aW9uKGZnKSB7CiAgeiA8LSBiZWdpbigKICAgIGMoMSwgMSwgMSksCiAgICBmZywKICAgICJDRyIsCiAgICBjZ191cGRhdGUgPSAiSFoyMDEzIiwKICAgIGdyYWRfdG9sID0gMWUtNiwKICAgIHN0ZXAwID0gIkhaIiwKICAgIHN0ZXBfbmV4dF9pbml0ID0gMSwKICAgIGFwcHJveF9hcm1pam8gPSBGQUxTRQogICkKICBhIDwtIHRha2UoeiwgZmcpCiAgYiA8LSB0YWtlKGEsIGZnKQogIGIkUyA8LSBjYmluZChhJHBhciAtIHokcGFyLCBiJHBhciAtIGEkcGFyKQogIGIkWSA8LSBjYmluZChhJGcgLSB6JGcsIGIkZyAtIGEkZykKICBiYXNpcyA8LSBxcihiJFMpCiAgc3RvcGlmbm90KGJhc2lzJHJhbmsgPT0gMikKICBiJFEgPC0gcXIuUShiYXNpcykKICBiCn0KCnogPC0gZW50cnkocXVhZCkKCiMgcHJvamVjdGlvbgpkb3QgPC0gZnVuY3Rpb24oeCwgeSA9IHgpIHN1bSh4ICogeSkKbm9ybTIgPC0gZnVuY3Rpb24oeCkgc3FydChkb3QoeCkpCnByb2plY3QgPC0gZnVuY3Rpb24oUSwgdikgZHJvcChjcm9zc3Byb2QoUSwgdikpCmxpZnQgPC0gZnVuY3Rpb24oUSwgdSkgZHJvcChRICUqJSB1KQpub3JtYWwgPC0gZnVuY3Rpb24oUSwgdikgdiAtIGxpZnQoUSwgcHJvamVjdChRLCB2KSkKb3V0c2lkZSA8LSBmdW5jdGlvbihRLCBnKSBub3JtMihub3JtYWwoUSwgZykpIC8gbm9ybTIoZykKCm91dHNpZGUoeiRRLCB6JGcpCgojIHJlZHVjZWQKbW9kZWwgPC0gZnVuY3Rpb24oeikgewogIFEgPC0geiRRCiAgbGJmZ3Nfb3BlcmF0b3IoY3Jvc3Nwcm9kKFEsIHokUyksIGNyb3NzcHJvZChRLCB6JFkpKQp9CgojIHBsYW5lLXN0ZXAKcGxhbmVfc3RlcCA8LSBmdW5jdGlvbih6LCBmZykgewogIFEgPC0geiRRCiAgSCA8LSBpZiAoaXMubnVsbCh6JFMpKSBpZGVudGl0eSBlbHNlIG1vZGVsKHopCiAgZCA8LSAtbGlmdChRLCBIKHByb2plY3QoUSwgeiRnKSkpCiAgYSA8LSB0YWtlKHosIGZnLCBkKQogIGEkUSA8LSBRCiAgYSRTIDwtIGtlZXAoeiRTLCBhJHBhciAtIHokcGFyLCAyKQogIGEkWSA8LSBrZWVwKHokWSwgYSRnIC0geiRnLCAyKQogIGEkb2xkX2cgPC0geiRnCiAgYQp9CgojIGZpcnN0LWluLXBsYW5lCmZvcmdldCA8LSBmdW5jdGlvbih6KSB7CiAgeiRTIDwtIHokWSA8LSBOVUxMCiAgegp9CgpmaXJzdF9pbl9wbGFuZSA8LSBmdW5jdGlvbihmZykgewogIHogPC0gZW50cnkoZmcpCiAgY29sZCA8LSBwbGFuZV9zdGVwKGZvcmdldCh6KSwgZmcpCiAgd2FybSA8LSBwbGFuZV9zdGVwKHosIGZnKQogIGMoc3RhcnQgPSB6JGYsIGVtcHR5ID0gY29sZCRmLCB0d29fcGFpcnMgPSB3YXJtJGYpCn0KCmZpcnN0X3N0ZXBzIDwtIHJiaW5kKAogIHF1YWRyYXRpYyA9IGZpcnN0X2luX3BsYW5lKHF1YWQpLAogIHF1YXJ0aWMgPSBmaXJzdF9pbl9wbGFuZShxdWFydGljKQopCmZpcnN0X3N0ZXBzCgojIHZpc2l0CnZpc2l0IDwtIGZ1bmN0aW9uKHosIGZnKSB7CiAgc3RvcGlmbm90KG91dHNpZGUoeiRRLCB6JGcpIDw9IDAuMSkKICByZXBlYXQgewogICAgeiA8LSBwbGFuZV9zdGVwKHosIGZnKQogICAgaWYgKHokb3B0JGlzX3Rlcm1pbmF0ZWQgfHwgb3V0c2lkZSh6JFEsIHokZykgPj0gMC45OSkgewogICAgICByZXR1cm4oeikKICAgIH0KICB9Cn0KCiMgY291bnQtcGxhbmUKYXRfZXhpdCA8LSBmdW5jdGlvbihmZykgewogIHN0YXJ0IDwtIGVudHJ5KGZnKQogIGNvbGQgPC0gdmlzaXQoZm9yZ2V0KHN0YXJ0KSwgZmcpCiAgd2FybSA8LSB2aXNpdChzdGFydCwgZmcpCiAgYyhlbXB0eSA9IGNvbGQkaXRlciAtIHN0YXJ0JGl0ZXIsIHR3b19wYWlycyA9IHdhcm0kaXRlciAtIHN0YXJ0JGl0ZXIpCn0KCnZpc2l0cyA8LSByYmluZChxdWFkcmF0aWMgPSBhdF9leGl0KHF1YWQpLCBxdWFydGljID0gYXRfZXhpdChxdWFydGljKSkKdmlzaXRzCgojIHBsYW5lLWNvbnRvdXJzCnBsYW5lX3Bsb3QgPC0gZnVuY3Rpb24oKSB7CiAgb2xkIDwtIHBhcigKICAgIG1mcm93ID0gYygyLCAxKSwKICAgIG1hciA9IGMoMi4zLCAyLjQsIDEuNjUsIDAuNiksCiAgICBtZ3AgPSBjKDEuMywgMC4yNSwgMCksCiAgICB0Y2wgPSAtMC4xNSwKICAgIGxhcyA9IDEsCiAgICBmYW1pbHkgPSAic2FucyIsCiAgICBjZXggPSAxLjA1CiAgKQogIG9uLmV4aXQocGFyKG9sZCkpCiAgcGFuZWwgPC0gZnVuY3Rpb24oZmcsIHRpdGxlKSB7CiAgICBhIDwtIGVudHJ5KGZnKQogICAgZW1wdHkgPC0gcGxhbmVfc3RlcChmb3JnZXQoYSksIGZnKQogICAgd2FybSA8LSBwbGFuZV9zdGVwKGEsIGZnKQogICAgZW5kIDwtIHZpc2l0KGEsIGZnKQogICAgcHJvamVjdF9wb2ludCA8LSBmdW5jdGlvbih6KSByZXYocHJvamVjdChhJFEsIHokcGFyIC0gYSRwYXIpKQogICAgdSA8LSBzZXEoLTAuMzUsIDEuMzUsIGxlbmd0aC5vdXQgPSAxODApCiAgICB2IDwtIHNlcSgtMC41MiwgMC41MiwgbGVuZ3RoLm91dCA9IDEyMCkKICAgIGxvc3MgPC0gZnVuY3Rpb24odSwgdikgZmckZm4oYSRwYXIgKyBsaWZ0KGEkUSwgYyh2LCB1KSkpCiAgICBzdXJmYWNlIDwtIG91dGVyKHUsIHYsIFZlY3Rvcml6ZShsb3NzKSkKICAgIGJsdWUgPC0gIiMwNzU5ODkiCiAgICBvcmFuZ2UgPC0gIiNBRDQ1MTAiCiAgICBpbmsgPC0gIiMyMDM2NDAiCiAgICBwbG90KAogICAgICBOQSwKICAgICAgeGxpbSA9IGMoLTAuMTgsIDEuMTMpLAogICAgICB5bGltID0gYygtMC4yMjUsIDAuMzM1KSwKICAgICAgYXNwID0gMSwKICAgICAgYXhlcyA9IEZBTFNFLAogICAgICB4YXhzID0gImkiLAogICAgICB5YXhzID0gImkiLAogICAgICB4bGFiID0gZXhwcmVzc2lvbih1WzJdKSwKICAgICAgeWxhYiA9IGV4cHJlc3Npb24odVsxXSksCiAgICAgIGNvbC5sYWIgPSBpbmsKICAgICkKICAgIGNvbnRvdXIoCiAgICAgIHUsCiAgICAgIHYsCiAgICAgIHN1cmZhY2UsCiAgICAgIGxldmVscyA9IGMoMC40NSwgMC42NSwgMSwgMS41LCAyLCAzLCA0LCA1LCA3LCA5LCAxMiksCiAgICAgIGFkZCA9IFRSVUUsCiAgICAgIGRyYXdsYWJlbHMgPSBGQUxTRSwKICAgICAgY29sID0gIiNCNUM5RDAiLAogICAgICBsd2QgPSAxLjE1CiAgICApCiAgICBheGlzKAogICAgICAxLAogICAgICBhdCA9IHNlcSgwLCAxLCAwLjI1KSwKICAgICAgY29sID0gIiM4MTk0OUIiLAogICAgICBjb2wuYXhpcyA9IGluaywKICAgICAgY2V4LmF4aXMgPSAwLjg1CiAgICApCiAgICBheGlzKAogICAgICAyLAogICAgICBhdCA9IGMoLS4yLCAwLCAuMiksCiAgICAgIGNvbCA9ICIjODE5NDlCIiwKICAgICAgY29sLmF4aXMgPSBpbmssCiAgICAgIGNleC5heGlzID0gMC44NQogICAgKQogICAgdGl0bGUobWFpbiA9IHRpdGxlLCBhZGogPSAwLCBsaW5lID0gMC4yLCBjZXgubWFpbiA9IDEuMDQsIGNvbC5tYWluID0gaW5rKQogICAgYTAgPC0gYygwLCAwKQogICAgZSA8LSBwcm9qZWN0X3BvaW50KGVtcHR5KQogICAgaCA8LSBwcm9qZWN0X3BvaW50KHdhcm0pCiAgICBsYXN0IDwtIHByb2plY3RfcG9pbnQoZW5kKQogICAgc2VnbWVudCA8LSBmdW5jdGlvbihmcm9tLCB0bywgY29sb3IsIG1hcmspIHsKICAgICAgbGluZXMocmJpbmQoZnJvbSwgdG8pLCBjb2wgPSAid2hpdGUiLCBsd2QgPSA1KQogICAgICBsaW5lcyhyYmluZChmcm9tLCB0byksIGNvbCA9IGNvbG9yLCBsd2QgPSAyLjUpCiAgICAgIHBvaW50cygKICAgICAgICB0b1sxXSwKICAgICAgICB0b1syXSwKICAgICAgICBwY2ggPSBtYXJrLAogICAgICAgIGNleCA9IDEuMTUsCiAgICAgICAgYmcgPSBjb2xvciwKICAgICAgICBjb2wgPSAid2hpdGUiLAogICAgICAgIGx3ZCA9IDEuNAogICAgICApCiAgICB9CiAgICBzZWdtZW50KGEwLCBlLCBvcmFuZ2UsIDIyKQogICAgc2VnbWVudChhMCwgaCwgYmx1ZSwgMjEpCiAgICBpZiAoZW5kJGl0ZXIgPiB3YXJtJGl0ZXIpIHsKICAgICAgc2VnbWVudChoLCBsYXN0LCBibHVlLCAyMSkKICAgICAgcG9pbnRzKAogICAgICAgIGhbMV0sCiAgICAgICAgaFsyXSwKICAgICAgICBwY2ggPSAyMSwKICAgICAgICBjZXggPSAxLjE1LAogICAgICAgIGJnID0gYmx1ZSwKICAgICAgICBjb2wgPSAid2hpdGUiLAogICAgICAgIGx3ZCA9IDEuNAogICAgICApCiAgICB9CiAgICBwb2ludHMoMCwgMCwgcGNoID0gMTksIGNvbCA9IGluaykKICAgIGxhYmVsIDwtIGZ1bmN0aW9uKHgsIHksIHdoYXQsIGNvbG9yKSB7CiAgICAgIHBhZCA8LSAwLjAxMgogICAgICBkeCA8LSBzdHJ3aWR0aCh3aGF0LCBmb250ID0gMikgLyAyICsgcGFkCiAgICAgIGR5IDwtIHN0cmhlaWdodCh3aGF0LCBmb250ID0gMikgLyAyICsgcGFkCiAgICAgIHJlY3QoeCAtIGR4LCB5IC0gZHksIHggKyBkeCwgeSArIGR5LCBjb2wgPSAiI0ZGRkZGRkU2IiwgYm9yZGVyID0gTkEpCiAgICAgIHRleHQoeCwgeSwgd2hhdCwgY29sID0gY29sb3IsIGZvbnQgPSAyKQogICAgfQogICAgbGFiZWwoMCwgLTAuMDg1LCAiU3RhcnQiLCBpbmspCiAgICBsYWJlbChlWzFdLCBlWzJdICsgMC4wOCwgIkVtcHR5Iiwgb3JhbmdlKQogICAgbGFiZWwoaFsxXSAtIDAuMDksIGhbMl0gLSAwLjA5NSwgIlR3byBwYWlycyIsIGJsdWUpCiAgfQogIHBhbmVsKHF1YWQsICJRdWFkcmF0aWMiKQogIHBhbmVsKHF1YXJ0aWMsICJXaXRoIHRoZSBxdWFydGljIHRlcm0iKQp9CnBsYW5lX3Bsb3QoKQoKIyBwbGFuZS1taW5pbXVtClEgPC0geiRRCkQgPC0gZGlhZyhjKDEsIDEwLCAxMDApKQp1IDwtIHNvbHZlKGNyb3NzcHJvZChRLCBEICUqJSBRKSwgLXByb2plY3QoUSwgeiRnKSkKYmVzdF9pbl9wbGFuZSA8LSB6JHBhciArIGxpZnQoUSwgdSkKY2JpbmQoY2FsY3VsYXRlZCA9IGJlc3RfaW5fcGxhbmUsIG9ic2VydmVkID0gdmlzaXQoeiwgcXVhZCkkcGFyKQoKIyBmdWxsLWdyYWRpZW50CmhlcmUgPC0gdmlzaXQoeiwgcXVhZCkKYyhpbl9wbGFuZSA9IG5vcm0yKHByb2plY3QoaGVyZSRRLCBoZXJlJGcpKSwgZnVsbCA9IG5vcm0yKGhlcmUkZykpCgojIHByZWNvbmRpdGlvbmVyCnByZWNvbmRpdGlvbmVyIDwtIGZ1bmN0aW9uKHopIHsKICBRIDwtIHokUQogIEggPC0gbW9kZWwoeikKICBzIDwtIHokU1ssIDJdCiAgeSA8LSB6JFlbLCAyXQogIHNpZ21hIDwtIG1pbigxZTE1LCBtYXgoMWUtMTUsIGRvdChzLCB5KSAvIGRvdCh5KSkpCiAgZnVuY3Rpb24odikgbGlmdChRLCBIKHByb2plY3QoUSwgdikpKSArIHNpZ21hICogbm9ybWFsKFEsIHYpCn0KCiMgZGVwYXJ0dXJlCmV4aXRfZGlyZWN0aW9uIDwtIGZ1bmN0aW9uKHosIGNvcnJlY3QpIHsKICBQIDwtIHByZWNvbmRpdGlvbmVyKHopCiAgZCA8LSAtUCh6JGcpCiAgaWYgKGNvcnJlY3QpIHsKICAgIGQgPC0gZCArIGNvcnJlY3Rpb24oeiwgUCkgKiB6JFNbLCAyXQogIH0KICBkCn0KCiMgY29ycmVjdGlvbgpjb3JyZWN0aW9uIDwtIGZ1bmN0aW9uKHosIFApIHsKICBnIDwtIHokZwogIHMgPC0geiRTWywgMl0KICB5IDwtIHokWVssIDJdCiAgcSA8LSBkb3QocywgeSkKICBiIDwtIChkb3QoeSwgUChnKSkgLSBkb3QoeSwgUCh5KSkgKiBkb3QocywgZykgLyBxKSAvIHEKICBtYXgoYiwgMC40ICogZG90KHMsIHokb2xkX2cpIC8gcSkKfQoKIyBsZWF2ZQpsZWF2ZSA8LSBmdW5jdGlvbih6LCBmZywgY29ycmVjdCkgewogIGQgPC0gZXhpdF9kaXJlY3Rpb24oeiwgY29ycmVjdCkKICBmaXJzdCA8LSB0YWtlKHosIGZnLCBkKQogIGZvbGxvdyhmaXJzdCwgZnVuY3Rpb24oYSkgdGFrZShhLCBmZykpCn0KCiMgcmV0dXJuLXRvLWNnCmVuZCA8LSB2aXNpdCh6LCBxdWFkKQpwYXRoIDwtIGxlYXZlKGVuZCwgcXVhZCwgY29ycmVjdCA9IFRSVUUpCmEgPC0gcGF0aFtbMV1dCmIgPC0gcGF0aFtbMl1dCmQgPC0gZXhpdF9kaXJlY3Rpb24oZW5kLCBUUlVFKQpjaG9zZW4gPC0gKGIkcGFyIC0gYSRwYXIpIC8gYiRhbHBoYQooY2hvc2VuICsgYSRnKSAvIGQKCiMgZXhpdHMKY29tcGFyZV9leGl0cyA8LSBmdW5jdGlvbihmZykgewogIHogPC0gdmlzaXQoZW50cnkoZmcpLCBmZykKICBzdG9waWZub3QoIXokb3B0JGlzX3Rlcm1pbmF0ZWQpCiAgcmVwb3J0IDwtIGZ1bmN0aW9uKGNvcnJlY3QpIHsKICAgIHBhdGggPC0gbGVhdmUoeiwgZmcsIGNvcnJlY3QpCiAgICB3b3JrIDwtIGJpbGwocGF0aClbWyJ0b3RhbCJdXQogICAgYyhleGl0ID0gcGF0aFtbMV1dJGYsIG5leHRfQ0cgPSBwYXRoW1syXV0kZiwgdG90YWwgPSB3b3JrKQogIH0KICByYmluZCgiTm8gY29ycmVjdGlvbiIgPSByZXBvcnQoRkFMU0UpLCAiQ0cgY29ycmVjdGlvbiIgPSByZXBvcnQoVFJVRSkpCn0KCiMgY29tcGFyZQpxdWFkcmF0aWNfcmVzdWx0IDwtIGNvbXBhcmVfZXhpdHMocXVhZCkKcXVhcnRpY19yZXN1bHQgPC0gY29tcGFyZV9leGl0cyhxdWFydGljKQpxdWFkcmF0aWNfcmVzdWx0CnF1YXJ0aWNfcmVzdWx0CgojIHVuaW50ZXJydXB0ZWQKdW5pbnRlcnJ1cHRlZCA8LSBmdW5jdGlvbihmZykgewogIHBhdGggPC0gZm9sbG93KGVudHJ5KGZnKSwgZnVuY3Rpb24oeikgdGFrZSh6LCBmZykpCiAgYmlsbChwYXRoKQp9Cgpjb250cm9scyA8LSByYmluZCgKICBxdWFkcmF0aWMgPSB1bmludGVycnVwdGVkKHF1YWQpLAogIHF1YXJ0aWMgPSB1bmludGVycnVwdGVkKHF1YXJ0aWMpCikKY29udHJvbHMK)

``` r

library(mize)
```

## Who gets to choose the second step?

A line search tries different values of \alpha in x + \alpha d. We get
to choose d by passing `direction = d` to
[`mize_step()`](https://jlmelville.github.io/mize/dev/reference/mize_step.md).
It should point downhill, i.e. g^T d \< 0 for the gradient g at x. Leave
out `direction` and the optimizer chooses d too.

You might reasonably try supplying a direction to `method = "L-BFGS"`.
You’d get an error. In `mize`, calculating the L-BFGS direction also
updates its memory of previous steps. Skipping that calculation could
lose a step. So we’ll keep the memory ourselves and use ordinary
steepest descent (`"SD"`) for the line search. It even comes up with the
right direction on the first iteration, -g.

The two methods that accept `direction` are unnormalized SD and
unpreconditioned CG. Use a Wolfe line search with no momentum or restart
rule.

We’ll use the Wood function, which consists of two Rosenbrock-like
valleys with a couple of extra terms tying them together. The minimum is
zero at (1,1,1,1).

Code for Wood’s function and its gradient

``` r

wood <- list(
  fn = function(x) {
    a <- 10 * (x[2] - x[1]^2)
    b <- 1 - x[1]
    r <- sqrt(90) * (x[4] - x[3]^2)
    d <- 1 - x[3]
    e <- sqrt(10) * (x[2] + x[4] - 2)
    f <- (x[2] - x[4]) / sqrt(10)
    a * a + b * b + r * r + d * d + e * e + f * f
  },
  gr = function(x) {
    u <- x[1]^2
    v <- x[3]^2
    c(
      400 * (u * x[1]) + (2 - 400 * x[2]) * x[1] - 2,
      (1101 * x[2] - 1000 * u + 99 * x[4] - 200) * 0.2,
      360 * (v * x[3]) + (2 - 360 * x[4]) * x[3] - 2,
      (1001 * x[4] - 900 * v + 99 * x[2] - 200) * 0.2
    )
  }
)
```

I’ll use `begin()` to set up the optimizer and `take()` to take one step
and check for convergence. Both return the parameters `par`, the
gradient `g` and the updated optimizer `opt`. These are our own R
functions. `take(z, fg, d)` calls
`mize_step(z$opt, z$par, fg, direction = d)`, then uses the step summary
to check for convergence. If we leave out `d`, we get the optimizer’s
usual step.

To see how the gradient changes over the first step, we’ll need the
gradient at the starting point. We can call
[`mize_step_summary()`](https://jlmelville.github.io/mize/dev/reference/mize_step_summary.md)
even before we’ve taken a step. With `calc_gr = TRUE` the summary gives
us the gradient in `g`. If we keep the returned `opt`, the first line
search can reuse that evaluation.

Code for starting, taking a step and checking convergence

For the comparisons to mean anything we’ll want the same line search
settings whichever method chooses the direction. I’ll use the
Hager–Zhang Wolfe search with `c2 = 0.1` and turn off the preference
L-BFGS usually has for trying a unit step.

``` r

begin <- function(x, fg, method, ...) {
  opt <- make_mize(
    method,
    par = x,
    fg = fg,
    line_search = "HZ",
    c2 = 0.1,
    try_newton_step = FALSE,
    max_iter = 200,
    ...
  )
  info <- mize_step_summary(opt, x, fg, calc_gr = TRUE)
  stopifnot(!info$opt$is_terminated)
  list(par = x, g = info$g, opt = check_mize_convergence(info))
}
```

Here’s the [stateful optimization
loop](https://jlmelville.github.io/mize/dev/articles/stateful.html)
we’ll use, one iteration at a time. The `direction` argument applies to
this step only. Its default, `NULL`, leaves the choice to `mize`.

``` r

take <- function(z, fg, d = NULL) {
  a <- mize_step(z$opt, z$par, fg, direction = d)
  if (a$opt$is_terminated) {
    stop(a$opt$message)
  }
  info <- mize_step_summary(a$opt, a$par, fg, z$par)
  stopifnot(
    !info$opt$is_terminated,
    identical(info$ls_outcome, "wolfe"),
    !is.null(a$g),
    !is.null(a$f)
  )
  a$opt <- check_mize_convergence(info)
  a$iter <- info$iter
  a$alpha <- info$alpha
  a
}
```

I want to know if the line search had to settle for an improving point
that failed the Wolfe conditions, or if we didn’t get back a gradient.
The checks above stop the example in either case.

``` r

x0 <- c(-3, -1, -3, -1)
z0 <- begin(x0, wood, "SD", ginf_tol = 1e-6)
one <- take(z0, wood)
one$par
#> [1]  0.75000 -0.35043  0.37525 -0.41289
```

How would L-BFGS choose the second direction? It needs to know how far
we moved, s, and how much the gradient changed, y. These two vectors
make up a *curvature pair*. We can get s by subtracting the old
parameters from the new ones, or by multiplying the direction by the
step length \alpha. The two calculations can round differently. Here
I’ll use the latter so we can match `mize`’s own L-BFGS.

``` r

p <- -z0$g
s <- one$alpha * p
y <- one$g - z0$g
H <- lbfgs_operator(cbind(s), cbind(y))
```

[`lbfgs_operator()`](https://jlmelville.github.io/mize/dev/reference/lbfgs_operator.md)
takes two matrices with one column per step, oldest first. What we get
back is a function. `H(g)` multiplies g by the L-BFGS approximation to
the inverse Hessian, saving us the trouble of constructing the matrix.
So here’s our L-BFGS step.

``` r

two <- mize_step(one$opt, one$par, wood, direction = -H(one$g))
two$par
#> [1] -1.025622  1.218022 -0.088151  0.609900
```

For my better idea I’m going to borrow a trick from conjugate gradient.
Add a multiple of the previous direction `p` to our L-BFGS direction.
I’ll use the Hestenes–Stiefel formula with a lower bound of zero (HS+),
and the same L-BFGS approximation as a preconditioner. That just means
using `H(g)` where we’d usually use `g` in the following calculation.

``` r

hs_plus <- function(h, p, y) {
  beta <- max(0, sum(y * h) / (sum(p * y) + .Machine$double.eps))
  -h + beta * p
}

d <- hs_plus(H(one$g), p, y)
other <- mize_step(one$opt, one$par, wood, direction = d)
other$par
#> [1] 0.24839 0.74442 0.63859 0.32796
```

Notice the first two arguments to
[`mize_step()`](https://jlmelville.github.io/mize/dev/reference/mize_step.md).
We’ve gone back to `one`, complete with the line search history and the
cost of getting there. Let’s count each function or gradient evaluation
as one call, so a function and a gradient together count as two.

``` r

score <- function(z) c(loss = z$f, calls = z$nf + z$ng)
rbind(first = score(one), "L-BFGS" = score(two), "HS+" = score(other))
#>           loss calls
#> first  187.750    10
#> L-BFGS  41.010    15
#> HS+     56.502    17
```

Well, that’s worse. We’ve spent two extra calls getting the function
down to only 56.5 instead of 41.01. Fortunately we’re under no
obligation to stop here.

## What does L-BFGS remember?

On the third iteration we’ll use the same rule in both cases. But we’ll
have two curvature pairs and we’ll disagree about the second one.
Whichever direction we chose, we have a perfectly good step and a
gradient at either end of it. Let’s keep them.

``` r

keep <- function(M, v, m) {
  M <- cbind(M, v, deparse.level = 0)
  M[, tail(seq_len(ncol(M)), m), drop = FALSE]
}

wood_step <- function(z, correct) {
  H <- lbfgs_operator(z$S, z$Y)
  h <- H(z$g)
  d <- if (correct) hs_plus(h, z$d, z$Y[, ncol(z$Y)]) else -h
  a <- take(z, wood, d)
  a$d <- d
  a$S <- keep(z$S, a$alpha * d, 5)
  a$Y <- keep(z$Y, a$g - z$g, 5)
  a
}
```

Here `z$d` is the previous direction, and the columns of `z$S` and `z$Y`
are the steps and gradient changes that we’ve saved. We keep the last
five pairs, the default in `mize`, and make a fresh `H` each time. Each
pair needs sufficient positive curvature. If one fails that check,
[`lbfgs_operator()`](https://jlmelville.github.io/mize/dev/reference/lbfgs_operator.md)
tells us which column it objected to.

Code for following a run to convergence and counting evaluations

``` r

follow <- function(z, next_step) {
  path <- list(z)
  while (!z$opt$is_terminated) {
    z <- next_step(z)
    path[[length(path) + 1]] <- z
  }
  stopifnot(z$opt$converged)
  path
}

bill <- function(path) {
  z <- path[[length(path)]]
  c(steps = z$iter, fn = z$nf, gr = z$ng, total = z$nf + z$ng)
}
```

Let’s repeat step two and keep going until the largest absolute
component of the gradient gets down to 10^{-6}. As we have to decide
whether to make the correction at each step, we might as well see what
happens if we make it every time.

``` r

one$d <- p
one$S <- cbind(s)
one$Y <- cbind(y)

wood_run <- function(correct) {
  follow(one, function(z) wood_step(z, correct(z$iter + 1)))
}

direct <- wood_run(function(i) FALSE)
once <- wood_run(function(i) i == 2)
always <- wood_run(function(i) TRUE)

rbind(
  "L-BFGS" = bill(direct),
  "HS+ once" = bill(once),
  "HS+ throughout" = bill(always)
)
#>                steps  fn  gr total
#> L-BFGS            50 191 142   333
#> HS+ once          23  64  42   106
#> HS+ throughout    29  72  44   116
```

That’s a much more satisfactory improvement. Our expensive second step
ended up saving us 227 calls. Have a look at what happened to the first
and third coordinates.

![Wood iterates in coordinates one and three. From the common first
point, L-BFGS heads left into the negative quadrant and loops around.
Adding HS+ once keeps both coordinates positive and gives a shorter
route to the
minimum.](composing-optimizers_files/figure-html/wood-path-1.png)

Each mark is an accepted step. The two paths start at the same point
after step one. The longer line at the bottom is a single L-BFGS step.

We’ve managed to get both coordinates positive on the first step. L-BFGS
promptly sends them both back again. Changing the direction changes the
entire line along which we search, including the step length we end up
with. This time both coordinates stay positive all the way to the
minimum.

Did we really reproduce the built-in methods?

The two extreme cases are already available in `mize`. We can compare
every point, gradient, function value, step length and evaluation count.
We need to match the line search settings too. In particular, L-BFGS
normally has a preference for trying a unit step that we’ve turned off
with `try_newton_step = FALSE`.

``` r

native <- function(method, ...) {
  z <- begin(x0, wood, method, ginf_tol = 1e-6, memory = 5, ...)
  follow(take(z, wood), function(z) take(z, wood))
}

observations <- function(path) {
  fields <- c("par", "g", "f", "alpha", "nf", "ng")
  lapply(path, function(z) z[fields])
}

lb <- native("L-BFGS")
hs <- native("CG", cg_update = "HS+", preconditioner = "L-BFGS")
identical(observations(direct), observations(lb))
#> [1] TRUE
identical(observations(always), observations(hs))
#> [1] TRUE
```

How much difference could that rounding make? On my machine replacing
`a$alpha * d` with `a$par - z$par` in `wood_step()` changed the L-BFGS
total from 313 evaluations to 302. You may well get different numbers on
yours.

What if we change step three instead?

Let’s try the correction just once, on each of steps two to seven.

``` r

change_one <- function(k) {
  path <- wood_run(function(i) i == k)
  c(
    changed = !identical(path[[k]]$d, direct[[k]]$d),
    work = bill(path)[["total"]]
  )
}

experiment <- sapply(2:7, change_one)
colnames(experiment) <- 2:7
experiment
#>           2   3   4   5   6   7
#> changed   1   1   1   0   0   1
#> work    106 355 314 333 333 250
```

Moving the correction to step three gives us 355 calls, compared with
333 for plain L-BFGS. Which one wins can vary from one machine to the
next.

The zeros on steps five and six are more interesting. We asked for a
change and got exactly the original result. The “plus” in HS+ sets a
negative coefficient to zero. On those two steps our bright idea for
improving the direction was to leave it alone.

I wouldn’t recommend making a special case of iteration two in your
optimization software on the strength of this example. It would be nice
to have some reason for interrupting an optimizer that didn’t involve
having already solved the problem.

## When would you interrupt CG?

Hager and Zhang give us a reason to interrupt CG in [The Limited Memory
Conjugate Gradient
Method](https://people.clas.ufl.edu/hager/files/lcg.pdf#page=7). This
time we’ll let CG choose its own directions until we spot an opportunity
to use L-BFGS. We’ll make one visit to a subspace, then return to CG.
The full L-CG_DESCENT algorithm can make many such visits and has a much
more economical way of keeping track of the subspace.

Suppose we take two steps of CG in three dimensions. Provided we didn’t
go in a straight line, the three points we’ve visited define a plane.
How much of the current gradient lies in that plane?

For a positive definite quadratic and linear CG with exact line
searches, we’d expect the gradient to be perpendicular to the plane.
We’ve already minimized over it. But our line searches are inexact, and
in general our functions aren’t quadratic either. Let’s see what happens
with a fairly innocuous-looking example.

f(x) = \frac{1}{2}(x_1^2 + 10 x_2^2 + 100 x_3^2) + \frac{k}{4} x_2^4 .

We’ll start with k=0 and see what damage we can do by setting it to 1
later on.

``` r

problem <- function(k) {
  w <- c(1, 10, 100)
  list(
    fn = function(x) sum(w * x^2) / 2 + k * x[2]^4 / 4,
    gr = function(x) w * x + c(0, k * x[2]^3, 0)
  )
}

quad <- problem(0)
quartic <- problem(1)
```

Let’s take two ordinary steps with the paper’s CG update and keep both
curvature pairs. We’ll use a QR decomposition of the two steps to get
perpendicular unit vectors spanning the plane. They’re the columns of
`Q`.

This time we’ll stop when the Euclidean length of the gradient gets down
to 10^{-6}. We can get the steps by subtracting successive parameter
vectors, so we don’t need to know which directions CG chose.

``` r

entry <- function(fg) {
  z <- begin(
    c(1, 1, 1),
    fg,
    "CG",
    cg_update = "HZ2013",
    grad_tol = 1e-6,
    step0 = "HZ",
    step_next_init = 1,
    approx_armijo = FALSE
  )
  a <- take(z, fg)
  b <- take(a, fg)
  b$S <- cbind(a$par - z$par, b$par - a$par)
  b$Y <- cbind(a$g - z$g, b$g - a$g)
  basis <- qr(b$S)
  stopifnot(basis$rank == 2)
  b$Q <- qr.Q(basis)
  b
}

z <- entry(quad)
```

Multiplying by Q^T gives the two coordinates of the projection of a
vector onto the plane. Multiplying those coordinates by Q puts the
projected vector back into three dimensions. Whatever’s left over must
be perpendicular to the plane.

``` r

dot <- function(x, y = x) sum(x * y)
norm2 <- function(x) sqrt(dot(x))
project <- function(Q, v) drop(crossprod(Q, v))
lift <- function(Q, u) drop(Q %*% u)
normal <- function(Q, v) v - lift(Q, project(Q, v))
outside <- function(Q, g) norm2(normal(Q, g)) / norm2(g)

outside(z$Q, z$g)
#> [1] 0.015363
```

The perpendicular component is only 1.5% as long as the gradient. So
much for having finished with the plane. Following section 3 of the
paper, we’ll go in when this ratio is at most 0.1, and leave when it
reaches 0.99. By then nearly all the gradient points out of the plane.

## Can L-BFGS use the steps CG took?

We could start a new L-BFGS optimization of the two-variable function

h(u) = f(x + Qu)

at u = (0,0), where x is the point we’ve reached after two CG steps. But
then we’re back to the problem we had on Wood. We’ve gone to the trouble
of collecting two curvature pairs. Can we make use of them before we
take a single step of L-BFGS?

By the chain rule the gradient of h is Q^T g, where g is the gradient of
f at the corresponding point. This also tells us how to convert the
gradient *differences* we collected on the way here. And all three
points lie in the plane, so the corresponding steps have coordinates Q^T
s. Our entire two-dimensional L-BFGS calculation can therefore start
with

``` r

model <- function(z) {
  Q <- z$Q
  lbfgs_operator(crossprod(Q, z$S), crossprod(Q, z$Y))
}
```

Now we can do the L-BFGS calculation in two dimensions. The direction we
get back has two components. Once we multiply it by Q it’s a perfectly
good three-dimensional direction for the **same line search we’ve been
using all along**. We’ve managed to avoid even having to write an R
function for h.

``` r

plane_step <- function(z, fg) {
  Q <- z$Q
  H <- if (is.null(z$S)) identity else model(z)
  d <- -lift(Q, H(project(Q, z$g)))
  a <- take(z, fg, d)
  a$Q <- Q
  a$S <- keep(z$S, a$par - z$par, 2)
  a$Y <- keep(z$Y, a$g - z$g, 2)
  a$old_g <- z$g
  a
}
```

Keep an eye on `Q` here. The most recent pair goes into `S` and `Y` and
the oldest one drops out. The coordinate system stays put for the whole
visit.

How much did bringing the two pairs with us help? Without them we’d
start with the identity in place of `H`, i.e. steepest descent in the
plane. Let’s try both ways from the very same point.

``` r

forget <- function(z) {
  z$S <- z$Y <- NULL
  z
}

first_in_plane <- function(fg) {
  z <- entry(fg)
  cold <- plane_step(forget(z), fg)
  warm <- plane_step(z, fg)
  c(start = z$f, empty = cold$f, two_pairs = warm$f)
}

first_steps <- rbind(
  quadratic = first_in_plane(quad),
  quartic = first_in_plane(quartic)
)
first_steps
#>            start   empty two_pairs
#> quadratic 3.5068 1.83508   0.39646
#> quartic   3.4709 0.58158   1.22543
```

Quite an advertisement for taking the trouble to transfer the curvature
information, at least until you read the second row. On the quartic we’d
have been better off forgetting everything. At least for one step.

Let’s keep going until the gradient points out of the plane.

``` r

visit <- function(z, fg) {
  stopifnot(outside(z$Q, z$g) <= 0.1)
  repeat {
    z <- plane_step(z, fg)
    if (z$opt$is_terminated || outside(z$Q, z$g) >= 0.99) {
      return(z)
    }
  }
}
```

``` r

at_exit <- function(fg) {
  start <- entry(fg)
  cold <- visit(forget(start), fg)
  warm <- visit(start, fg)
  c(empty = cold$iter - start$iter, two_pairs = warm$iter - start$iter)
}

visits <- rbind(quadratic = at_exit(quad), quartic = at_exit(quartic))
visits
#>           empty two_pairs
#> quadratic     2         1
#> quartic       3         2
```

Starting with the two pairs saves one step *in the plane* on each
problem. The second step on the quartic makes a rather good recovery.

![Two contour plots in the plane of the first two CG steps. On the
quadratic the transferred direction goes straight to the center. On the
quartic the same rule takes two steps, passing below the center before
turning
back.](composing-optimizers_files/figure-html/plane-contours-1.png)

Contours of the function in the plane, seen from above. The square is
the first step starting with an empty memory. Circles show the steps
starting with the two pairs from CG.

Did we really find the minimum in one step on the quadratic?

The Hessian of the quadratic is D = \mathrm{diag}(1,10,100). Setting the
gradient of h to zero gives Q^T D Q u = -Q^T g, where g is the gradient
on entry. That’s only a two by two system to solve.

``` r

Q <- z$Q
D <- diag(c(1, 10, 100))
u <- solve(crossprod(Q, D %*% Q), -project(Q, z$g))
best_in_plane <- z$par + lift(Q, u)
cbind(calculated = best_in_plane, observed = visit(z, quad)$par)
#>       calculated    observed
#> [1,]  8.8992e-01  8.8992e-01
#> [2,] -9.7892e-03 -9.7892e-03
#> [3,]  8.8992e-06  8.8992e-06
```

## What can we take back out of the plane?

On the quadratic, how much further would another step of L-BFGS in the
plane get us?

``` r

here <- visit(z, quad)
c(in_plane = norm2(project(here$Q, here$g)), full = norm2(here$g))
#>   in_plane       full 
#> 1.8010e-14 8.9529e-01
```

We’ve reduced the gradient in the plane to practically zero. Meanwhile
the full gradient is still very much with us. If we went on projecting
it into the plane we’d be throwing away almost the entire gradient.

Hager and Zhang use the L-BFGS approximation for the part in the plane
and multiply the perpendicular part by a positive number \sigma. Here’s
their preconditioner applied to a vector v, where v\_\perp = v - QQ^T v.

Pv = QH(Q^T v) + \sigma v\_\perp .

This is where it pays to have kept the **full** curvature pairs. We use
their projections for `H` as before, including the step we just took.
For \sigma we use s^T y / y^T y from that last pair, with upper and
lower bounds. The step s lies in the plane, but the gradient change y
needn’t.

``` r

preconditioner <- function(z) {
  Q <- z$Q
  H <- model(z)
  s <- z$S[, 2]
  y <- z$Y[, 2]
  sigma <- min(1e15, max(1e-15, dot(s, y) / dot(y)))
  function(v) lift(Q, H(project(Q, v))) + sigma * normal(Q, v)
}
```

We could leave in the direction -Pg. Or we could do what we did on Wood
and add a multiple of the previous direction. It worked so well last
time.

``` r

exit_direction <- function(z, correct) {
  P <- preconditioner(z)
  d <- -P(z$g)
  if (correct) {
    d <- d + correction(z, P) * z$S[, 2]
  }
  d
}
```

Code for the CG correction on departure

I’ll use Hager and Zhang’s formula from [section
4](https://people.clas.ufl.edu/hager/files/lcg.pdf#page=8) with \theta=1
and \eta=0.4. Here we’re adding a multiple of the last displacement s.
Multiplying a direction by the step length divides its coefficient by
the same amount, so this gives us the same correction as using the
direction itself.

``` r

correction <- function(z, P) {
  g <- z$g
  s <- z$S[, 2]
  y <- z$Y[, 2]
  q <- dot(s, y)
  b <- (dot(y, P(g)) - dot(y, P(y)) * dot(s, g) / q) / q
  max(b, 0.4 * dot(s, z$old_g) / q)
}
```

If you’re comparing this with equation (4.10), `old_g` is the gradient
before the last step in the plane. The denominator in the lower bound
simplifies to s^T y because L-BFGS maps the latest projected gradient
change Q^T y back to the projected step Q^T s. Since s lies in the
plane, s^T P^{-1}s = s^T y.

## Giving CG its job back

The next bit of code is my favorite part of this exercise. To resume CG
we leave out an argument.

``` r

leave <- function(z, fg, correct) {
  d <- exit_direction(z, correct)
  first <- take(z, fg, d)
  follow(first, function(a) take(a, fg))
}
```

The first call to `take()` supplies our direction for the step out of
the plane. The next call lets CG choose. It uses the direction we just
gave it as its previous direction.

Can we see that happening? If we’d started CG afresh, it would have
chosen -g. Instead we expect -g + \beta d, where d is the direction we
left in. Let’s recover the direction CG chose by dividing the
displacement by the step length. Then we can work out \beta
independently for each of the three coordinates.

``` r

end <- visit(z, quad)
path <- leave(end, quad, correct = TRUE)
a <- path[[1]]
b <- path[[2]]
d <- exit_direction(end, TRUE)
chosen <- (b$par - a$par) / b$alpha
(chosen + a$g) / d
#> [1] 2.2259 2.2259 2.2259
```

The same nonzero number three times. Good.

## Was it worth interrupting CG?

From here on we’ll always bring the two pairs from CG into the plane. We
can reuse the very same point at the end of that visit to try two ways
out. Both use the preconditioner P. The only thing we change is whether
to add the CG correction to -Pg.

The first two columns show the function value as we leave and one
ordinary CG step later. The last column counts all the calls up to
convergence, including the cost of getting into and out of the plane.

Code for running both departures from the same point

``` r

compare_exits <- function(fg) {
  z <- visit(entry(fg), fg)
  stopifnot(!z$opt$is_terminated)
  report <- function(correct) {
    path <- leave(z, fg, correct)
    work <- bill(path)[["total"]]
    c(exit = path[[1]]$f, next_CG = path[[2]]$f, total = work)
  }
  rbind("No correction" = report(FALSE), "CG correction" = report(TRUE))
}
```

``` r

quadratic_result <- compare_exits(quad)
quartic_result <- compare_exits(quartic)
quadratic_result
#>                     exit    next_CG total
#> No correction 0.03465258 2.8321e-03    38
#> CG correction 0.00080951 8.6844e-06    50
quartic_result
#>                  exit next_CG total
#> No correction 0.18702 0.13879   160
#> CG correction 0.19333 0.14922   120
```

On the quadratic, the correction reduces the function value on exit by a
factor of about 43. Give CG one more step and the advantage has
increased to a factor of 326. The uncorrected version finishes in fewer
calls.

On the quartic we get a slightly worse function value on leaving the
plane. It’s still worse after the next step of CG. This time the
correction saves 40 evaluations.

One fairly obvious experiment remains. What if we’d just left CG alone?

``` r

uninterrupted <- function(fg) {
  path <- follow(entry(fg), function(z) take(z, fg))
  bill(path)
}

controls <- rbind(
  quadratic = uninterrupted(quad),
  quartic = uninterrupted(quartic)
)
controls
#>           steps  fn  gr total
#> quadratic    30  61  61   122
#> quartic      59 124 124   248
```

By our count of evaluations, the visit paid for itself both times. I
chose these examples because two steps of CG put us in a position to try
this out. We haven’t timed any of the R code, including forming the
basis and rebuilding the L-BFGS approximation.

## Trying your own idea

On Wood we asked “is this iteration two?” With L-CG_DESCENT we asked
“how much of the gradient is in that plane?” In both cases the answer
helped us decide when to change the rule for choosing a direction. On
Wood we supplied both directions ourselves. With CG we could leave
`direction` out again as soon as we’d finished interfering.

If you have a direction you’d like to try, keep the `opt` and `par` from
just before the interesting step. Take it twice, once with your
direction and once with the original one. If you need an L-BFGS
approximation, keep the steps and gradient changes too.
[`lbfgs_operator()`](https://jlmelville.github.io/mize/dev/reference/lbfgs_operator.md)
will quite happily use a pair of vectors collected by somebody else.

And do let both runs finish. Otherwise I’d still be trying to improve
the second step on Wood.
