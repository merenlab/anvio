/**
 * Javascript library to visualize anvi'o charts
 *
 *  Authors: A. Murat Eren <a.murat.eren@gmail.com>
 *           Ozcan Esen
 *           Isaac Fink <iafink@uchicago.edu>
 *           Matthew Klein <mtt.l.kln@gmail.com>
 *           Gökmen Göksel
 *           Tobias Paczian
 *
 *  Copyright 2015-2021, The anvi'o project (http://anvio.org)
 *
 * Anvi'o is a free software. You can redistribute this program
 * and/or modify it under the terms of the GNU General Public
 * License as published by the Free Software Foundation, either
 * version 3 of the License, or (at your option) any later version.
 *
 * You should have received a copy of the GNU General Public License
 * along with anvi'o. If not, see <http://opensource.org/licenses/GPL-3.0>.
 *
 * @license GPL-3.0+ <http://opensource.org/licenses/GPL-3.0>
 */

var request_prefix = getParameterByName('request_prefix');
var VIEWER_WIDTH = window.innerWidth || document.documentElement.clientWidth || document.getElementsByTagName('body')[0].clientWidth;

var current_state_name = "";

var layers;
var coverage;
var variability;
var maxVariability = 0;
var maxCountOverCoverage = 0;
var indels;
var geneParser;
var contextSvg;
var state;
var layers_ordered;
var visible_layers;
var contig_id;
var page_header;
var highlight_gene;
var gene_mode;
var sequence;
var charts;
var brush;
var inspect_mode;
var highlightBoxes;
// gene_callers_id strings (for the inspected split) that matched a function search on the main
// page. populated in loadAll() from localStorage. see search.js.
var search_highlighted_genes = [];
// solid pale-amber soft-pill accent for those genes — opaque so it never blends with the
// translucent grey band behind the gene arrows, and a quiet contrast to the green gene arrows.
var search_highlight_color = '#F7DFBB';
var indels_enabled;
var show_nucleotides = true;
var maxNucleotidesInWindow = 300;
var minNucleotidesInWindow = 30;
var gene_offset_y = 0;
var select_boxes = {};
var curr_height;
var show_cags_in_split = true;
var thresh_count_gene_colors = 1;
var order_gene_colors_by_count = true;
var indel_sequences = {};
var indel_sequence_counter = 0;
var indel_sequence_preview_length = 60;
var chart_margin;
var chart_content_width;
// read percent identity histograms for the inspected split (null if the profile does not have them).
// see `get_identity_histograms_for_split` in bottleroutes.py for its structure.
var identity_histograms = null;
// why identity histograms are not available (shown in the settings panel when identity_histograms is null)
var identity_histograms_unavailable_reason = null;


function escape_html(value) {
  return String(value).replace(/[&<>"']/g, function(character) {
    return {
      '&': '&amp;',
      '<': '&lt;',
      '>': '&gt;',
      '"': '&quot;',
      "'": '&#39;'
    }[character];
  });
}


function get_indel_sequence_key(indel) {
  indel_sequence_counter += 1;
  return 'indel_sequence_' + indel_sequence_counter;
}


function show_indel_sequence(sequence_key) {
  show_sequence_modal('INDEL Sequence', indel_sequences[sequence_key]);
}


function get_indel_sequence_cell_html(indel) {
  var sequence = indel['sequence'] || '';

  if(sequence.length <= indel_sequence_preview_length) {
    return '<code style="white-space: normal; word-break: break-all; color: inherit;">' + escape_html(sequence) + '</code>';
  }

  var sequence_key = get_indel_sequence_key(indel);
  var sequence_header = '>' + indel['type'] + '_pos_' + indel['pos'] + '_contig_pos_' + indel['pos_in_contig'] + '_length_' + indel['length'];
  indel_sequences[sequence_key] = sequence_header + '\n' + sequence;

  return '<a href="#" onclick="show_indel_sequence(\'' + sequence_key + '\'); return false;">' +
         '<code style="white-space: normal; word-break: break-all; color: inherit;">' + escape_html(sequence.substring(0, indel_sequence_preview_length)) + '[...]</code>' +
         '</a>';
}


function get_indel_popover_html(indel) {
  var type = (indel['type'] == 'INS') ? 'Insertion' : 'Deletion';

  // a deletion that starts in an earlier split is shown in this split, but its position is in the split where it starts
  var position_row;
  if(indel.hasOwnProperty('starts_in_split')) {
    position_row = '<tr><td>Starts in split</td><td>' + escape_html(indel['starts_in_split']) + '</td></tr>';
  } else {
    position_row = '<tr><td>Position in split</td><td>' + (indel.hasOwnProperty('pos_in_split') ? indel['pos_in_split'] : indel['pos']) + '</td></tr>';
  }

  var deleted_region_row = '';
  if(indel['type'] == 'DEL') {
    deleted_region_row = '<tr><td>Deleted region in contig</td><td>' + indel['pos_in_contig'] + ' - ' + (indel['pos_in_contig'] + indel['length'] - 1) + '</td></tr>';
  }

  return '<span class="popover-close-button" onclick="$(this).closest(\'.popover\').popover(\'hide\');"></span> \
          <h3>' + type + '</h3> \
          <table class="table table-striped" style="width: 100%; text-align: left; font-size: 12px;"> \
              ' + position_row + ' \
              <tr><td>Position in contig</td><td>' + indel['pos_in_contig'] +'</td></tr> \
              ' + deleted_region_row + ' \
              <tr><td>Reference</td><td>' + escape_html(indel['reference']) +'</td></tr> \
              <tr><td>Sequence</td><td>' + get_indel_sequence_cell_html(indel) +'</td></tr> \
              <tr><td>Type</td><td>' + type +'</td></tr> \
              <tr><td>Length</td><td>' + indel['length'] +'</td></tr> \
              <tr><td>Count</td><td>' + indel['count'] +'</td></tr> \
              <tr><td>Corresponding gene call</td><td>' + ((indel['corresponding_gene_call'] == -1) ? 'No gene or in partial gene': indel['corresponding_gene_call']) +'</td></tr> \
              <tr><td>Codon order in gene</td><td>' + ((indel['codon_order_in_gene'] == -1) ? 'No gene or in noncoding gene': indel['codon_order_in_gene']) +'</td></tr> \
              <tr><td>Base position in codon</td><td>' + ((indel['base_pos_in_codon'] == 0) ? 'No gene or in noncoding gene': indel['base_pos_in_codon']) +'</td></tr> \
              <tr><td>Coverage</td><td>' + indel['coverage'] +'</td></tr> \
          </table>';
}

function loadAll() {
    info("Initiated");
    $.ajaxPrefilter(function(options) {
        if (request_prefix) {
            options.url = request_prefix + options.url;
            if (options.type.toLowerCase() == 'post')
            {
                options.data += '&csrfmiddlewaretoken=' + getCookie('csrftoken');
            }
        }
        return options;
    });

    $('.colorpicker').colpick({
        layout: 'hex',
        submit: 0,
        colorScheme: 'light',
        onChange: function(hsb, hex, rgb, el, bySetColor) {
            $(el).css('background-color', '#' + hex);
            $(el).attr('color', '#' + hex);

            if (!bySetColor) $(el).val(hex);
        }
    }).keyup(function() {
        $(this).colpickSetColor(this.value);
    });

    contig_id = getParameterByName('id');
    highlight_gene = getParameterByName('highlight_gene') === 'true';
    gene_mode = getParameterByName('gene_mode') === 'true';

    // if this split was highlighted on the main page via a function (annotation) search, mark the
    // matching genes so the user doesn't have to click every gene to find them. in gene_mode
    // `contig_id` is a gene id rather than a split name, so this is a no-op there.
    if (!gene_mode) {
        try {
            let shg = JSON.parse(localStorage.search_highlighted_genes || '{}');
            if (shg[contig_id]) {
                search_highlighted_genes = shg[contig_id].map(x => '' + x);
            }
        } catch (e) { /* malformed or absent key: feature stays inactive */ }
    }

    state = typeof localStorage.state === 'undefined' ? {} : JSON.parse(localStorage.state);

    // Give URL parameter priority so `anvi-inspect` can force SNVs on initial load.
    const showSnvsParam = getParameterByName('show_snvs');
    if (showSnvsParam !== null && showSnvsParam !== '') {
        state['snvs_enabled'] = showSnvsParam === 'true';
    } else if (state['snvs_enabled'] == null) {
        state['snvs_enabled'] = false;
    }

    if (state['show_highlights'] == null) {
        state['show_highlights'] = true;
    }

    const endpoint = gene_mode ? 'charts_for_single_gene' : 'charts';

    info("Sending ajax request to gather split data");
    $.ajax({
            type: 'POST',
            cache: false,
            url: '/data/' + endpoint + '/' + encodeURIComponent(state['order-by']) + '/' + encodeURIComponent(contig_id),
            data: {'state': JSON.stringify(state)},
            success: function(response) {
                info("Received split data from the server");
                state = response['state'];

                // Initialize SNV visibility before processing variability so maxVariability is computed correctly.
                const showSnvsParam = getParameterByName('show_snvs');
                if (showSnvsParam !== null && showSnvsParam !== '') {
                    state['snvs_enabled'] = showSnvsParam === 'true';
                } else if (state['snvs_enabled'] == null) {
                    state['snvs_enabled'] = false;
                }

                page_header = response.title;
                layers = response.layers;
                coverage = response.coverage;
                sequence = response.sequence;
                identity_histograms = response.identity_histograms || null;
                identity_histograms_unavailable_reason = response.identity_histograms_unavailable_reason ||
                    "Read identity histograms are not available for this page.";
                variability = [];
                indels = [];

                info("Building variability table");
                for (var i=0; i<coverage.length; i++) {
                    variability[i] = [];
                    for (var l=0; l<4; l++) {
                        variability[i][l] = [];
                        for (var h=0; h<coverage[i].length; h++) {
                            if (response.variability[i][l].hasOwnProperty(h)) {
                                variability[i][l].push(response.variability[i][l][h]);
                                if (state['snvs_enabled'] && response.variability[i][l][h] > maxVariability) {
                                    maxVariability = response.variability[i][l][h];
                                }
                            } else {
                                variability[i][l].push(0);
                            }
                        }
                    }
                }
                state['snvs_enabled'] = state['snvs_enabled'] ?? getParameterByName('show_snvs') === 'true';

                competing_nucleotides = response.competing_nucleotides;
                indels = response.indels;

                info("Building indels table");
                for(var i=0; i<indels.length; i++) {
                  var ikeys = Object.keys(indels[i]);
                  for(var j=0; j<ikeys.length; j++) {
                    let ccVal = indels[i][ikeys[j]]["count"]/indels[i][ikeys[j]]["coverage"];
                    if(ccVal > maxCountOverCoverage) maxCountOverCoverage = ccVal;
                    if(maxCountOverCoverage >= 1) {
                      maxCountOverCoverage = 1;
                      i = indels.length;
                      break;
                    }
                  }
                }

                previous_contig_name = response.previous_contig_name;
                next_contig_name = response.next_contig_name;
                index = response.index;
                total = response.total;
                genes = response.genes;

                // if the gene is in reverse direction, we here we will add
                // a reversed copy of the amino acid sequence so we can show
                // residuies in the right order when the user zooms in, but
                // still return the correct amino acid sequence when they want
                // to copy it through the interface.
                for(gene_entry_id in genes){
                    if(genes[gene_entry_id].call_type == 1 && typeof genes[gene_entry_id].aa_sequence != "undefined"){
                        if(genes[gene_entry_id].direction == "r") {
                            genes[gene_entry_id].aa_sequence_to_display = genes[gene_entry_id].aa_sequence.split('').reverse().join('');
                        }
                    }
                }

                if(layers.length == 0){
                    console.log('Warning: no layers returned')
                }

                next_str = " | next &gt;&gt;&gt;";
                prev_str = "&lt;&lt;&lt; prev | ";
                position = index + " of " + total;

                // anvi-server uses iframes for prettier urls, links need to be open _top
                var target_str = '';

                if (self != top) {
                    target_str = 'target="_top"';
                }

                inspect_mode = 'inspect';

                if (gene_mode) {
                    inspect_mode = 'inspect_gene';
                }
                else if (highlight_gene) {
                    inspect_mode = 'inspect_context';
                }

                if(next_contig_name)
                    next_str = '<a onclick="localStorage.state = JSON.stringify(state);" href="' + generate_inspect_link({'type': inspect_mode, 'item_name': next_contig_name, 'show_snvs': state['snvs_enabled']}) +'" '+target_str+'> | next &gt;&gt;&gt;</a>';

                if(previous_contig_name)
                    prev_str = '<a onclick="localStorage.state = JSON.stringify(state);" href="' + generate_inspect_link({'type': inspect_mode, 'item_name': previous_contig_name, 'show_snvs': state['snvs_enabled']}) + '" '+target_str+'>&lt;&lt;&lt; prev | </a>';

                $('#window-title').html("anvi-inspect: " + page_header);
                $('#header').append("<strong>" + page_header + "</strong> detailed");
                $('#split-settings').append("<p style='text-align: center'>" + prev_str + position + next_str + "</p>");
                $('#split-settings').append("<p style='text-align: center; margin-top: -10px; margin-bottom: 15px;'><a href='#' onclick='showSearchItemsDialog();'>Select or Search Item</a></p>");

                $('#range-box').append(`<div style="display: inline-block; margin-bottom:10px;" class="form-inline"> \
                                        Selection range from
                                            <input class="form-control input-xs col-4" id="brush_start" type="text" value="0" size="3">
                                        to
                                            <input class="form-control input-xs col-4" id="brush_end" type="text" value="${sequence ? sequence.length : 0}" size="3">\
                                    </div>`);

                info("Checking for gene functional annotations");
                geneParser = new GeneParser(genes);

                if(!state['highlight-genes']) state['highlight-genes'] = {};
                if(state['show_insertion_size_whiskers'] == null) state['show_insertion_size_whiskers'] = true;
                if(state['min-insertion-length-whisker'] == null) state['min-insertion-length-whisker'] = 50;
                $("#toggle_insertion_size_whiskers_box").attr("checked", state['show_insertion_size_whiskers']);
                $("#minInsertionLengthWhiskerInput").val(state['min-insertion-length-whisker']);
                state['min-indel-coverage'] = 0;
                //$("#minIndelInput").val(state['min-indel-coverage']);

                if(state['show_snvs'] == null) {
                  state['show_snvs'] = state['snvs_enabled']!=null ? (state['snvs_enabled'] && maxVariability!=0) : false;
                }
                indels_enabled = maxCountOverCoverage != 0;
                if(!indels_enabled || state['show_indels'] == null) state['show_indels'] = indels_enabled;
                state['snv_scale_bottom'] = state['snv_scale_dir_up'] = state['snvs_enabled'] || indels_enabled;
                if(state['fixed-y-scale'] == null) state['fixed-y-scale'] = false;

                // adjust menu options
                manageSNVsState(state, maxVariability);

                if (!indels_enabled && (!state['snvs_enabled'] || maxVariability == 0)) {
                    console.log("Hiding SNVs and indels due to the condition being met.");
                    // Code to hide SNVs and indels
                } else {
                    console.log("SNVs and indels should be visible.");
                }

                // create function color menu and table; set default color states
                $('#gene_color_order').append($('<option>', {
                  value: 'Source',
                  text: 'Source'
                }));
                if(!state.hasOwnProperty('source-colors')) {
                  state['source-colors'] = default_source_colors;
                }
                generateFunctionColorTable(state['source-colors'], "Source", highlight_genes=state['highlight-genes'], show_cags_in_split);
                for(fn of getFunctionalAnnotations()) {
                  $('#gene_color_order').append($('<option>', {
                    value: fn,
                    text: fn
                  }));
                  let prop = fn.toLowerCase() + '-colors';
                  if(!state.hasOwnProperty(prop)) {
                    state[prop] = getCustomColorDict(fn);
                  }
                }

                // show SNVs and indels?
                if(state['snvs_enabled']) {
                  let numSNVs = 0;
                  for(var i = 0; i < competing_nucleotides.length; i++) {
                    for(var key in competing_nucleotides[i]) {
                      if(competing_nucleotides[i].hasOwnProperty(key)) numSNVs++;
                    }
                  }
                  if(state['show_snvs'] && numSNVs > 1000) {
                    state['show_snvs'] = false;
                    $("#toggle_snv_box").val("checked", "unchecked");
                    $("div.snvs-disabled").append("WARNING: A total of " + numSNVs + " SNVs were dedected on this page and are not shown to optimize perfomance. Use the settings panel to show them.");
                    $("div.snvs-disabled").fadeIn(300);
                  }
                }
                if(indels_enabled) {
                  let numIndels = 0;
                  for(var i = 0; i < indels.length; i++) {
                    for(var key in indels[i]) {
                      if(indels[i].hasOwnProperty(key)) numIndels++;
                    }
                  }
                  if(state['show_indels'] && numIndels > 1000) {
                    state['show_indels'] = false;
                    $("div.indels-disabled").append("WARNING: A total of " + numIndels + " INDELs were dedected on this page and are not shown to optimize perfomance. Use the settings panel to show them.");
                    $("div.indels-disabled").fadeIn(300);
                  }
                }
                if(state.hasOwnProperty('show_snvs')){
                  $('#toggle_snv_box').attr("checked", state['show_snvs']);
                }

                if(state.hasOwnProperty('show_indels')){
                  $('#toggle_indel_box').attr("checked", state['show_indels']);
                }

                if(state.hasOwnProperty('snv_scale_bottom')){
                  $("#snv_scale_box").attr("checked", state['snv_scale_bottom']);
                }

                if(state.hasOwnProperty('snv_scale_dir_up')){
                  $("#scale_dir_box").attr("checked", state['snv_scale_dir_up']);
                }

                if(state.hasOwnProperty('fixed-y-scale')){
                  $('#fixed_ys_box').attr("checked", state['fixed-y-scale']);
                }

                $('#toggle_highlight_box').attr("checked", "checked");
                $('#toggle_nucl_box').attr("checked", "checked");

                if (identity_histograms) {
                    // histograms are shown by default when they are available, unless a state says otherwise
                    if (state['show_identity_histograms'] == null) {
                        state['show_identity_histograms'] = true;
                    }

                    // smoothed (area) display by default, unless a state says otherwise
                    if (state['smooth_identity_histograms'] == null) {
                        state['smooth_identity_histograms'] = true;
                    }

                    $('#toggle_identity_histograms_box').prop("checked", Boolean(state['show_identity_histograms']));
                    $('#toggle_identity_histograms_smooth_box').prop("checked", Boolean(state['smooth_identity_histograms']));
                } else {
                    // the option stays in the settings panel, but greyed out with an explanation
                    $('#toggle_identity_histograms_box').prop("checked", false).prop("disabled", true);
                    $('#identity_histograms_picker').addClass('disabled').attr('title', 'Read identity histograms are not available for this profile');
                    $('#toggle_identity_histograms_smooth_box').prop("checked", false).prop("disabled", true);
                    $('#identity_histograms_smooth_picker').addClass('disabled').attr('title', 'Read identity histograms are not available for this profile');
                    $('#identity_histograms_unavailable').text(identity_histograms_unavailable_reason + ' ')
                        .append($('<a>').attr({'href': 'https://anvio.org/help/main/programs/anvi-profile/#read-identity-histograms', 'target': '_blank'})
                                        .text('Read the docs'))
                        .show();
                }

                createCharts(state);
                $('.loading-screen').hide();

                // on initial load from main interface
                if(state['state-name'] != current_state_name) {
                    current_state_name = state['state-name'];

                    $.ajax({
                        type: 'GET',
                        cache: false,
                        url: '/state/get/' + state['state-name'],
                        success: function(response) {
                            try {
                                // FIXME: This means we are likely in stand-alone mode where the inspection page
                                // is called via `anvi-inspect` and without going through the main interface.
                                // In this case there is no state, and no other data to be read from, and we
                                // fail to show SNVs and INDELs even when they are there, which is not the best
                                // behavior here. leaving this here so we remember:

                                if (!response || response.length < 2) {
                                   // We didn't get what we expect -- let's go back?
                                    return;
                                }

                                clusteringData = response[1]['data'];
                                info("Loading ordering data");
                                loadOrderingAdditionalData(response[1]);
                            } catch (e) {
                                console.error("Exception thrown", e.stack);
                                toastr.error('Failed to parse state data, ' + e);
                            } finally {
                                waitingDialog.hide();
                            }
                        },
                        error: function(jqXHR, textStatus, errorThrown) {
                            console.error("AJAX error: ", textStatus, errorThrown);
                            toastr.error('Failed to load state data from the server. Please try again later.');
                            waitingDialog.hide();
                        }
                    });
                }

                info("Setting event listeners");
                $('#brush_start, #brush_end').keydown(function(ev) {
                    if (ev.which == 13) {
                        let start = parseInt($('#brush_start').val());
                        let end = parseInt($('#brush_end').val());

                        if (!isNumber(start) || !isNumber(end) || start < 0 || start > sequence.length || end < 0 || end > sequence.length) {
                            alert(`Invalid value, value needs to be in range 0-${sequence.length}.`);
                            return;
                        }

                        if (start >= end) {
                            alert('Starting value cannot be greater or equal to the ending value.');
                            return;
                        }

                        brush.extent([start, end]);
                        brush(d3.select(".brush").transition());
                        brush.event(d3.select(".brush").transition());
                    }
                });

                document.body.addEventListener("keydown", function(ev) {
                    if(ev.which == 83) { // S = 83
                      toggleSettingsPanel();
                    } else if(!($('#brush_start', '#brush_end').is(':focus')) && (ev.which == 37 || ev.which == 39)) {
                      let start = parseInt($('#brush_start').val());
                      let end = parseInt($('#brush_end').val());

                      if(ev.which == 37 && ev.shiftKey) {
                        start--;
                        end--;
                        if(start < 0) return;
                      } else if(ev.which == 39 && ev.shiftKey) {
                        start++;
                        end++;
                        if(end > sequence.length) return;
                      } else if(ev.which == 37) { // Left arrow = 37
                        start -= 3;
                        end -= 3;
                        if(start < 0) return;
                      } else if(ev.which == 39) { // Right arrow = 39
                        start += 3;
                        end += 3;
                        if(end > sequence.length) return;
                      }

                      $('#brush_start').val(start);
                      $('#brush_end').val(end);

                      brush.extent([start, end]);
                      brush(d3.select(".brush").transition());
                      brush.event(d3.select(".brush").transition());

                      display_nucleotides();
                      drawArrows(start, end, $('#gene_color_order').val(), gene_offset_y, Object.keys(state['highlight-genes']));
                    }
                });

                $('#gene_color_order').change(function() {
                    state['gene-fn-db'] = $(this).val();
                    resetFunctionColors(state[$(this).val().toLowerCase() + '-colors']);
                    redrawArrows();
                    $(this).blur();
                });

                $('#thresh_count').on('keydown', function(e) {
                  if (e.keyCode == 13) { // 13 = enter key
                    filterColorTable($(this).val());
                    $(this).blur();
                  }
                });

                $('#minInsertionLengthWhiskerInput').on('keydown', function(e) {
                  if(e.keyCode == 13) { // 13 = enter key
                    if($(this).val() < 0 || $(this).val() > 999999) {
                      alert("Invalid value, value needs to be in range 0-999999");
                    } else {
                      state['min-insertion-length-whisker'] = $(this).val();
                      createCharts(state);
                      $(this).blur();
                    }
                  }
                });

                /*$('#minIndelInput').on('keydown', function(e) {
                  if(e.keyCode == 13) { // 13 = enter key
                    if($(this).val() < 0 || $(this).val() > 9999) {
                      alert("Invalid value, value needs to be in range 0-9999");
                    } else {
                      state['min-indel-coverage'] = $(this).val();
                      $(this).blur();
                    }
                  }
                });*/

                $('#toggle_snv_box').on('change', function() {
                  waitingDialog.show('Drawing ...',
                      {
                          dialogSize: 'sm',
                          onShow: function() {
                              toggleSNVs();
                              waitingDialog.hide();
                          },
                      });
                  if($('div.snvs-disabled').length > 0) $('div.snvs-disabled').remove();
                });
                $('#toggle_indel_box').on('change', function() {
                  waitingDialog.show('Drawing ...',
                      {
                          dialogSize: 'sm',
                          onShow: function() {
                              toggleIndels();
                              waitingDialog.hide();
                          },
                      });
                  if($('div.indels-disabled').length > 0) $('div.indels-disabled').remove();
                });
                $('#toggle_insertion_size_whiskers_box').on('change', function() {
                  waitingDialog.show('Drawing ...',
                      {
                          dialogSize: 'sm',
                          onShow: function() {
                              toggleInsertionSizeWhiskers();
                              waitingDialog.hide();
                          },
                      });
                });
                $('#snv_scale_box').on('change', function() {
                  waitingDialog.show('Drawing ...',
                      {
                          dialogSize: 'sm',
                          onShow: function() {
                              toggleSNVScalePosition();
                              waitingDialog.hide();
                          },
                      });
                });
                $('#scale_dir_box').on('change', function() {
                  waitingDialog.show('Drawing ...',
                      {
                          dialogSize: 'sm',
                          onShow: function() {
                              toggleScaleDir();
                              waitingDialog.hide();
                          },
                      });
                });
                $('#fixed_ys_box').on('change', function() {
                  waitingDialog.show('Drawing ...',
                      {
                          dialogSize: 'sm',
                          onShow: function() {
                              toggleFixedYScale();
                              waitingDialog.hide();
                          },
                      });
                });
                $('#toggle_identity_histograms_box').on('change', function() {
                  toggleIdentityHistograms();
                });
                $('#toggle_identity_histograms_smooth_box').on('change', function() {
                  state['smooth_identity_histograms'] = $(this).is(':checked');
                  if (showIdentityHistograms()) createCharts(state);
                });
                $('#toggle_highlight_box').on('change', function() {
                  toggleHighlightBoxes();
                });
                $('#toggle_nucl_box').on('change', function() {
                  toggle_nucleotide_display();
                });
            }
        });
}

function manageSNVsState(state, maxVariability) {
    // Hide or show elements based on SNVs and indels state
    if (!indels_enabled && (!state.snvs_enabled || (maxVariability === 0 && !state.snvs_enabled))) {
        $('#toggleSNVIndelTable').hide();
        $("#indels").hide();
        $('#settings-section-info-SNV-warning').append("Note: SNVs and indels are disabled for this split.");
        $('#settings-section-info-SNV-warning').show();
    } else {
        if (!indels_enabled) {
            $('#indels').hide();
            $('#indels_picker').hide();
            $('#snv_picker').show();
            $('#toggleSNVIndelTable').show();
            $('#settings-section-info-SNV-warning').append("Note: indels are disabled for this split.");
            $('#settings-section-info-SNV-warning').show();
        }
        else if (!state.snvs_enabled || maxVariability === 0) {
            $('#snv_picker').hide();
            $('#toggleSNVIndelTable').show();
            state['snv_scale_bottom'] = state['snv_scale_dir_up'] = false;
            $('#snv_scale_box, #scale_dir_box').attr("checked", "unchecked");
            $('#settings-section-info-SNV-warning').append("Note: SNVs are disabled for this split.");
            $('#settings-section-info-SNV-warning').show();
        }
    }
}

function drawHighlightBoxes() {
  info("Drawing vertical highlight boxes");
  var nucl_shown = $("#DNA_sequence").length > 0;

  var width = VIEWER_WIDTH * .80;

  var start = $('#brush_start').val(), end = $('#brush_end').val();

  highlightBoxes.attr("height", curr_height);
  $("#highlightBoxesSvg").empty();
  var nBoxes = nucl_shown ? end - start : 100;
  var endpts = nucl_shown ? getGeneEndpts(start, end) : [];
  for(var i = 0; i < nBoxes; i++) {
    highlightBoxes.append("rect")
                  .attr("id", "highlight_" + i)
                  .attr("class", "highlightbox")
                  .attr("x", i*(width/nBoxes))
                  .attr("width", (width/nBoxes))
                  .attr("height", curr_height)
                  .attr("fill", endpts.includes(i) ? "red" : "#989898")
                  .attr("fill-opacity", 0)
                  .attr("transform", "translate(50,20)");
  }
}

function drawAAHighlightBoxes() {
  info("Drawing amino acid highlight boxes");
  var endpts = getGeneEndpts($('#brush_start').val(), $('#brush_end').val());

  $('#context-container').on('mouseover', function(e) {
    if(!e.target.id.startsWith("AA_")) return;
    var box_num = parseFloat(get_box_id_for_AA(e.target, "highlight_").substring(10));
    var marked = endpts.includes(box_num) || endpts.includes(box_num+2);
    $('#highlight_' + box_num + ', #highlight_' + (box_num+1) + ', #highlight_' + (box_num+2)).attr('fill-opacity', 0.25).attr('fill', marked ? 'red' : '#989898');
  }).mouseout(function(e) {
    if(!e.target.id.startsWith("AA_")) return;
    var box_num = parseFloat(get_box_id_for_AA(e.target, "highlight_").substring(10));
    $('#highlight_' + box_num + ', #highlight_' + (box_num+1) + ', #highlight_' + (box_num+2)).attr('fill-opacity', 0);

    if(endpts.includes(box_num)) {
      $('#highlight_' + (box_num+1) + ', #highlight_' + (box_num+2)).attr('fill', '#989898');
    } else if(endpts.includes(box_num+2)) {
      $('#highlight_' + box_num + ', #highlight_' + (box_num+1)).attr('fill', '#989898');
    }
  });
}

function get_box_id_for_AA(aa, id_start) {
  var aa_x = Math.round($(aa).attr("x")*100)/100;
  var id = $('[id^=' + id_start + ']').filter(function() {
    return Math.round($(this).attr("x")*100)/100 == aa_x;
  }).attr("id");
  return id;
}


 /*
  *  Generates functional annotation color table for a given color palette.
  *
  *  @param fn_colors :       dict matching each category to a hex color code to override defaults
  *  @param fn_type :         string indicating function category type
  *  @param highlight_genes : a dictionary matching specific gene caller IDs to hex colors to override other coloring
  *  @param filter_to_split : if true, filters categories to only those shown in the split
  *  @param sort_by_count   : if true, sort annotations by # occurrences, otherwise sort alphabetically
  *  @param thresh_count    : int indicating min # occurences required for a given category to be included in the table
  */
function generateFunctionColorTable(fn_colors, fn_type, highlight_genes=null, filter_to_split=true, sort_by_count=order_gene_colors_by_count, thresh_count=thresh_count_gene_colors) {
  info("Generating gene functional annotation color table");

  let db, counts;
  if(fn_type == 'Source') {
    db = default_source_colors;
  } else {
    counts = [];

    // Traverse categories
    for(gene of genes) {
      let cag = getCagForType(gene.functions, fn_type);
      counts.push(cag ? cag : "None");
    }

    // Get counts for each category
    counts = counts.reduce((counts, val) => {
      counts[val] = counts[val] ? counts[val]+1 : 1;
      return counts;
    }, {});

    // Filter by count
    let count_removed = 0;
    counts = Object.fromEntries(
      Object.entries(counts).filter(([cag,count]) => {
        if(count < thresh_count) count_removed += count;
        return count >= thresh_count || cag == "None";
      })
    );

    // Save pre-sort order
    let order = {};
    for(let i = 0; i < Object.keys(counts).length; i++) {
      order[Object.keys(counts)[i]] = i;
    }

    // Sort categories
    counts = Object.fromEntries(
      Object.entries(counts).sort(function(first, second) {
        return sort_by_count ? second[1] - first[1] : first[0].localeCompare(second[0]);
      })
    );
    if(count_removed > 0) counts["Other"] = count_removed;

    // Create custom color dict from categories
    db = getCustomColorDict(fn_type, cags=Object.keys(counts), order=order);
  }

  // Override default values with any values supplied to fn_colors
  if(fn_colors) {
    Object.keys(db).forEach(cag => { if(Object.keys(fn_colors).includes(cag)) db[cag] = fn_colors[cag] });
  }

  $('#tbody_function_colors').empty();
  Object.keys(db).forEach(category =>
    appendColorRow(fn_type == 'Source' ? category : category + " (" + counts[category] + ")", category, db[category])
  );

  $('.colorpicker').colpick({
      layout: 'hex',
      submit: 0,
      colorScheme: 'light',
      onChange: function(hsb, hex, rgb, el, bySetColor) {
          $(el).css('background-color', '#' + hex);
          $(el).attr('color', '#' + hex);
          let category = el.id.substring(7).replaceAll('_', ' ');
          state[$('#gene_color_order').val().toLowerCase() + '-colors'][category] = '#' + hex;
          if (!bySetColor) $(el).val(hex);
      }
  }).keyup(function() {
      $(this).colpickSetColor(this.value);
  });

  if(highlight_genes) {
    for(gene of genes) {
      let gene_id = "" + gene.gene_callers_id;
      if(Object.keys(highlight_genes).includes(gene_id)) appendColorRow("Gene ID: " + gene_id, gene_id, highlight_genes[gene_id], prepend=true);
    }
    $('.colorpicker').colpick({
        layout: 'hex',
        submit: 0,
        colorScheme: 'light',
        onChange: function(hsb, hex, rgb, el, bySetColor) {
            $(el).css('background-color', '#' + hex);
            $(el).attr('color', '#' + hex);
            let category = el.id.substring(7).replaceAll('_', ' ');
            state['highlight-genes'][category] = '#' + hex;
            if (!bySetColor) $(el).val(hex);
        }
    }).keyup(function() {
        $(this).colpickSetColor(this.value);
    });
  }
}

function toggleSNVs() {
  console.log("Toggling SNV markers (" + Math.round(Date.now()/1000) + ")");
  state['show_snvs'] = !state['show_snvs'];
  createCharts(state);
}

function toggleIndels() {
  console.log("Toggling indel markers (" + Math.round(Date.now()/1000) + ")");
  state['show_indels'] = !state['show_indels'];
  createCharts(state);
}

function toggleInsertionSizeWhiskers() {
  console.log("Toggling insertion size whiskers (" + Math.round(Date.now()/1000) + ")");
  state['show_insertion_size_whiskers'] = !state['show_insertion_size_whiskers'];
  createCharts(state);
}

function toggleIdentityHistograms() {
  state['show_identity_histograms'] = !state['show_identity_histograms'];
  createCharts(state);
}

function showIdentityHistograms() {
  return Boolean(state['show_identity_histograms'] && identity_histograms);
}

function getIdentityHistogramPanelWidth() {
  // the width of the bars area of each histogram, scaled with the screen but kept readable
  return Math.round(Math.max(110, Math.min(180, VIEWER_WIDTH * 0.1)));
}

function toggleSNVScalePosition() {
  state['snv_scale_bottom'] = !state['snv_scale_bottom'];
  createCharts(state);
}

function toggleScaleDir() {
  state['snv_scale_dir_up'] = !state['snv_scale_dir_up'];
  createCharts(state);
}

function toggleFixedYScale() {
  state['fixed-y-scale'] = !state['fixed-y-scale'];
  createCharts(state);
}

function toggleHighlightBoxes() {
  info("Togging highlight boxes");
  if(state['show_highlights']) {
    $('#highlightBoxesSvg').empty();
    $('#highlight-boxes').css('pointer-events', 'none');
    $('#context-container').off('mouseover mouseout');
  } else {
    drawHighlightBoxes();
    if($('#DNA_sequence').length == 1) drawAAHighlightBoxes();
    $('#highlight-boxes').css('pointer-events', 'all');
  }
  state['show_highlights'] = !state['show_highlights'];
}

function toggleGeneIDColor(gene_id, color="#FF0000") {
  if(gene_id in state['highlight-genes']) {
    removeGeneIDColor(gene_id);
  } else {
    addGeneIDColor(gene_id, color);
  }
}

function addGeneIDColor(gene_id, color="#FF0000") {
  state['highlight-genes'][gene_id] = color;
  appendColorRow("Gene ID: " + gene_id, gene_id, color, prepend=true);

  $('.colorpicker').colpick({
      layout: 'hex',
      submit: 0,
      colorScheme: 'light',
      onChange: function(hsb, hex, rgb, el, bySetColor) {
          $(el).css('background-color', '#' + hex);
          $(el).attr('color', '#' + hex);
          let category = el.id.substring(7).replaceAll('_', ' ');
          state['highlight-genes'][category] = '#' + hex;
          if (!bySetColor) $(el).val(hex);
      }
  }).keyup(function() {
      $(this).colpickSetColor(this.value);
  });

  // define arrow marker
  contextSvg.select('#contextSvgDefs')
      .append('svg:marker')
      .attr('id', 'arrow_' + gene_id)
      .attr('markerHeight', 2)
      .attr('markerWidth', 2)
      .attr('orient', 'auto')
      .attr('refX', 0)
      .attr('refY', 0)
      .attr('viewBox', '-5 -5 10 10')
      .append('svg:path')
        .attr('d', 'M 0,0 m -5,-5 L 5,0 L -5,5 Z')
        .attr('fill', state['highlight-genes'][gene_id]);

  redrawArrows();
}

function removeGeneIDColor(gene_id) {
  delete state['highlight-genes'][gene_id];
  $('#picker_row_' + gene_id).remove();
  contextSvg.select('#contextSvgDefs').select('#arrow_' + gene_id).remove();

  redrawArrows();
}

function redrawArrows() {
  info("Redrawing gene arrows");
  resetArrowMarkers();
  drawArrows(parseInt($('#brush_start').val()), parseInt($('#brush_end').val()), $('#gene_color_order').val(), gene_offset_y, Object.keys(state['highlight-genes']));
}

function defineArrowMarkers(fn_type, cags=null, noneMarker=true) {
  if(!cags) cags = Object.keys(getCustomColorDict(fn_type));
  if(noneMarker) cags = ["None"].concat(cags);
  cags.forEach(category => {
    if(category.indexOf(',') != -1) category = category.substr(0,category.indexOf(','));
    if(category.indexOf(';') != -1) category = category.substr(0,category.indexOf(';'));
    if(category.indexOf('!!!') != -1) category = category.substr(0,category.indexOf('!!!'));
    let color;
    if(fn_type) {
      let prop = fn_type.toLowerCase() + '-colors';
      color = state[prop][category] ? state[prop][category] : "#808080";
    } else {
      // highlighted gene id
      color = state['highlight-genes'][category];
    }
    contextSvg.select('#contextSvgDefs').append('svg:marker')
        .attr('id', 'arrow_' + getCleanCagCode(category) )
        .attr('markerHeight', 2)
        .attr('markerWidth', 2)
        .attr('orient', 'auto')
        .attr('refX', 0)
        .attr('refY', 0)
        .attr('viewBox', '-5 -5 10 10')
        .append('svg:path')
          .attr('d', 'M 0,0 m -5,-5 L 5,0 L -5,5 Z')
          .attr('fill', color);
  });
}

function resetArrowMarkers() {
  info("Resetting arrow markers");
  $('#contextSvgDefs').empty();

  defineArrowMarkers($('#gene_color_order').val());
  defineArrowMarkers(null, cags=Object.keys(state['highlight-genes']), noneMarker=false);
}

/*
 * Sets gene colors for the selected category type to the default set
 *
 * Params:
 * - fn_colors: If set, resets state to this dictionary instead of the defaults.
 */
function resetFunctionColors(fn_colors=null) {
  info("Resetting functional annotation colors");
  if($('#gene_color_order') == null) return;
  let prop = $('#gene_color_order').val().toLowerCase() + '-colors';
  Object.assign(state[prop], fn_colors ? fn_colors : getCustomColorDict($('#gene_color_order')));

  generateFunctionColorTable(state[prop],
                             $('#gene_color_order').val(),
                             state['highlight-genes'],
                             show_cags_in_split);
}

function toggleShowCagsInSplit() {
  show_cags_in_split = !show_cags_in_split;
  generateFunctionColorTable(state[$('#gene_color_order').val().toLowerCase() + '-colors'],
                             $('#gene_color_order').val(),
                             state['highlight-genes'],
                             show_cags_in_split);
}

function toggle_nucleotide_display() {
  info("Toggling nucleotide display");
  show_nucleotides = !show_nucleotides;
  if(show_nucleotides) {
    display_nucleotides();
  } else {
    contextSvg.select("#DNA_sequence").remove();
    contextSvg.select("#AA_sequence").remove();
    contextSvg.select("#solids").remove();
    contextSvg.attr("height", 150);
    $("#gene-chart").attr("transform", "translate(50, 10)");
    $("#context-chart").attr("transform", "translate(50, 80)");
    $("#gene-arrow-chart").attr("transform", "translate(50, -10)");
    gene_offset_y = 0;
    drawHighlightBoxes();
    $('#context-container').off('mouseover mouseout');
  }
}

/*
 * Sequence styling inspired by the integrated genomics viewer:
 * http://software.broadinstitute.org/software/igv/
 */
function display_nucleotides() {
  info("Drawing nucleotides");
  if(!show_nucleotides) return;

  contextSvg.select("#DNA_sequence").remove();
  contextSvg.select("#AA_sequence").remove();
  contextSvg.select("#solids").remove();

  var margin = {top: 20, right: 50, bottom: 150, left: 50};
  var width = VIEWER_WIDTH * .80;

  let start = parseInt($('#brush_start').val());
  let end = parseInt($('#brush_end').val());

  if(end - start > maxNucleotidesInWindow || end - start < minNucleotidesInWindow) {
    contextSvg.attr("height", 150);
    $("#gene-chart").attr("transform", "translate(50, 10)");
    $("#context-chart").attr("transform", "translate(50, 80)");
    $("#gene-arrow-chart").attr("transform", "translate(50, -10)");
    gene_offset_y = 0;
    $('#context-container').off('mouseover mouseout');
    return;
  }

  let curSeq = sequence.substring(start, end);

  var nucleotideDefs = contextSvg.append('defs');
  var linearGradient = nucleotideDefs.append('linearGradient')
                                     .attr('id', 'solids')
                                     .attr('x1', "0")
                                     .attr('y1', "0")
                                     .attr('x2', "1")
                                     .attr('y2', "0");

  // define nucleotide color gradient
  for(var i = 0; i < curSeq.length; i++) {
    var txtColor;
    switch(curSeq[i]) {
      case "A":
        txtColor = "rgb(0,144,0)";
        break;
      case "G":
        txtColor = "rgb(208,104,7)";
        break;
      case "T":
        txtColor = "rgb(255,41,26)";
        break;
      case "C":
        txtColor = "rgb(53,48,220)";
        break;
      default:
        txtColor = "black";
    }

    linearGradient.append('svg:stop')
                  .attr('offset', "" + i/curSeq.length)
                  .attr('style', "stop-color:" + txtColor + ";stop-opacity:1");

    if(i < curSeq.length-1) {
      linearGradient.append('svg:stop')
                    .attr('offset', "" + (i+1)/curSeq.length)
                    .attr('style', "stop-color:" + txtColor + ";stop-opacity:1");
    } else {
      linearGradient.append('svg:stop')
                    .attr('offset', "1")
                    .attr('style', "stop-color:" + txtColor + ";stop-opacity:1");
    }
  }

  /* width of monospaced character per font size */
  var nucl_text_font = width/((end-start)*.6002738402061856);

  var nucl_sequence = contextSvg.append("text")
                                .text(sequence.substring(start, end))
                                .attr("id", "DNA_sequence")
                                .attr("fill", "url(#solids)")
                                .attr("class", "noselect")
                                .attr("font-size", nucl_text_font);
  var dna_seq_height = contextSvg.select("#DNA_sequence")[0][0].getBBox().height;
  var nucl_text_y = .75*dna_seq_height;
                   nucl_sequence.attr("y", nucl_text_y)
                                .attr("font-family", "monospace")
                                .attr("transform", "translate(" + (margin.left) + ", 10)");

  var show_AAs = false;
  geneParser["data"].forEach(function(gene){
    if(gene.start_in_split < end-2 && gene.stop_in_split > start+2) show_AAs = true;
  });

  if(show_AAs) {
    var aa_sequence = contextSvg.append("g")
                                .attr("id", "AA_sequence")
                                .attr("class", "noselect")
                                .attr('transform', 'translate(50, 10)');

    var textWidth = width/(end-start);
    var prev_gene_stop = 0;
    var offset_y = 0;
    var overlapping_genes = false;

    geneParser["data"].sort((a,b) => a.start_in_split > b.start_in_split? 1 : -1).forEach(function(gene){
      if(gene.start_in_split < end-2 && gene.stop_in_split > start+2) {
        display_AA(gene);
      }
    });

    function display_AA(gene) {
      var aa_string = "";
      var rect_x = 0;
      var buffer, aa_i, aa_f;
      if(gene.start_in_split > start) {
        buffer = gene.start_in_split - start;
        aa_i = 0;
      } else {
        buffer = (gene.stop_in_split - start) % 3;
        aa_i = Math.ceil((start-gene.start_in_split)/3);
      }
      aa_f = Math.floor((Math.min(end, gene.stop_in_split) - gene.start_in_split)/3);
      rect_x += textWidth * buffer;

      if(gene.start_in_split < prev_gene_stop) {
        offset_y = offset_y == 0 ? 5+dna_seq_height : 0;
        overlapping_genes = true;
      }

      if(gene.call_type == 1 && typeof gene.aa_sequence != "undefined") {
        var aas_in_window = null

        // determine in which order amino acids are shown based on the direction
        // of the gene:
        if(gene.direction == "r") {
            aas_in_window = gene.aa_sequence_to_display.substring(aa_i, aa_f);
            aa_string += "STP\xa0" + aas_in_window.split('').join('\xa0\xa0') + "\xa0";
        } else {
            aas_in_window = gene.aa_sequence.substring(aa_i, aa_f);
            aa_string += "\xa0" + aas_in_window.split('').join('\xa0\xa0') + "\xa0STP";
        }

        aas_in_window += "\xa0";

        for(var i = 0; i < aas_in_window.length; i++) {
          aa_sequence.append("rect")
                     .attr("id", "AA_" + i)
                     .attr("height", dna_seq_height)
                     .attr("width", 3*textWidth)
                     .attr("x", rect_x)
                     .attr("y", dna_seq_height + offset_y)
                     .attr("fill", i % 2 == 0 ? "rgb(144,137,250)" : "rgb(81,68,211)");
          rect_x += (3*textWidth);
        }

        aa_sequence.append("text")
                  .text(aa_string)
                  .attr('font-size', nucl_text_font)
                  .attr("font-family", "monospace")
                  .attr("fill", "white")
                  .attr("x", buffer*textWidth)
                  .attr("y", dna_seq_height + .67*dna_seq_height + offset_y);

        if(gene.direction == "r") {
          aa_sequence.append("rect")
                     .attr("height", 1.1*dna_seq_height)
                     .attr("width", aas_in_window.length*3*textWidth)
                     .attr("x", buffer*textWidth)
                     .attr("y", dna_seq_height + offset_y)
                     .attr("fill", "red")
                     .attr("fill-opacity", 0.1);
        }
      }
      prev_gene_stop = gene.stop_in_split;
    }
  }

  var extra_y = dna_seq_height +
                (show_AAs? dna_seq_height : 0) +
                (overlapping_genes? 5+dna_seq_height : 0);

  contextSvg.attr("height", 150 + extra_y);

  // reposition gene arrow chart
  $("#gene-chart").attr("transform", "translate(50, " + (20+extra_y) + ")");
  $("#context-chart").attr("transform", "translate(50, " + (90+extra_y) + ")");
  $("#gene-arrow-chart").attr("transform", "translate(50, " + (10+extra_y) + ")");
  gene_offset_y = 10+extra_y;

  if(state['show_highlights']) {
    drawHighlightBoxes();
    drawAAHighlightBoxes();
  }
}


function show_selected_sequence() {
    let range = charts[0].xScale.domain();

    // who knows?
    range[0] = Math.max(range[0], 0);
    range[1] = Math.min(range[1], sequence.length);

    show_sequence_modal(`Sequence [${range[0]}, ${range[1]}]`,
        `${page_header} range:${range[0]},${range[1]}\n` + sequence.substring(range[0], range[1]));
}

function computeGCContent(window_size, step_size) {
    info("Computing GC content");
    let gc_array = [];
    let padding = parseInt(window_size / 2);

    if (step_size > 0) {
        for (let i=padding; i < sequence.length - padding; i = i + step_size) {
            let gc_count = 0;

            for (let j=i; j < i + window_size; j++) {
                let pos = j - padding;

                if (sequence[pos] == 'C' || sequence[pos] == 'G' || sequence[pos] == 'c' || sequence[pos] == 'g') {
                    gc_count++;
                }
            }

            gc_array.push(gc_count / window_size);
        }
    }

    return gc_array;
}


function showOverlayGCContentDialog() {
    if (typeof sessionStorage.gc_overlay_settings !== 'undefined') {
        let gc_overlay_settings = JSON.parse(sessionStorage.gc_overlay_settings);

        $('#gc_window_size').val(gc_overlay_settings['gc_window_size']);
        $('#gc_step_size').val(gc_overlay_settings['gc_step_size']);

        $('#gc_overlay_color').attr('color', gc_overlay_settings['gc_overlay_color']);
        $('#gc_overlay_color').css('background-color', gc_overlay_color['gc_overlay_color']);

    }

    $('#GCContentOverlayDialog').modal('show');
}


function applyOverlayGCContent() {
    info("Applying GC content overlay");
    let gc_overlay_settings = {
        'gc_window_size': $('#gc_window_size').val(),
        'gc_step_size': $('#gc_step_size').val(),
        'gc_overlay_color': $('#gc_overlay_color').attr('color')
    }

    sessionStorage.gc_overlay_settings = JSON.stringify(gc_overlay_settings);
    createCharts(state);
}


function resetOverlayGCContent() {
    info("Resetting GC content overlay");
    delete sessionStorage.gc_overlay_settings;
    createCharts(state);
}


function showSetMaxValuesDialog() {
    var table = '<table class="table borderless"><thead class="thead-light"><tr><th>Sample</th><th>Max Coverage</th><th>Limit Max Coverage</th></tr></thead><tbody>';

    var max_coverage_values;
    var has_max_coverage_values = (typeof sessionStorage.max_coverage !== 'undefined');
    if (has_max_coverage_values) {
        max_coverage_values = JSON.parse(sessionStorage.max_coverage);
    }

    var j=0;
    for (i in layers_ordered) {
        var layer_name = layers_ordered[i];
        var layer_index = layers.indexOf(layer_name);

        if (!(state['layers'].hasOwnProperty(layer_name) && (parseFloat(state['layers'][layer_name]['height']) == 0 || state['layers'][layer_name]['visible'] === false))) {
            var max_val
            var actual_max_val = GetMaxMin(coverage[layer_index])['Max'];
            if (has_max_coverage_values) {
                max_val = max_coverage_values[j];
            } else {
                max_val = 0;
            }

            table += '<tr> \
                        <td>' + layer_name + '</td> \
                        <td><a href="#" onclick="$(\'#max_multiple\').val(\'' + actual_max_val + '\')">' + actual_max_val + '</a></td> \
                        <td style="text-align: center;"><input class="form-control input-sm max-coverage-input" type="text" size="5" value="' + max_val + '"/></td> \
                      </tr>';

            j++;
        }
    }

    table += '<tr> \
                <td>Set Max for all samples:</td> \
                <td>&nbsp;</td> \
                <td style="text-align: center;"><div class="input-group">\
                    <input class="form-control input-sm" id="max_multiple" type="text" size="5" value="0"/> \
                        <span class="input-group-btn"> \
                            <button type="button" class="btn btn-outline-primary btn-sm" onclick="$(\'.max-coverage-input\').val($(\'#max_multiple\').val());">Set</button> \
                        </span> \
                    </div> \
                </td> \
            </tr>';


    $('#setMaxValuesDialog .modal-body').empty().append(table + '</tbody></table>');
    $('#setMaxValuesDialog').modal('show');
}

function applyMaxValues() {
    info("Applying max values");
    var max_values = []
    $('#setMaxValuesDialog .modal-body tbody tr').each(function(index, row) {
        max_values.push(parseInt($(row).find('td:last input').val()));
    });

    sessionStorage.max_coverage = JSON.stringify(max_values);
    createCharts(state);
}


function resetMaxValues() {
    info("Resetting max values");
    delete sessionStorage.max_coverage;
    createCharts(state);
}


function showSearchItemsDialog() {
    $('#searchItemDialog').modal('show');
    $('#searchItemDialog .search-results').empty();
}

function search_items(search_query, page) {
    if (typeof page === 'undefined') {
        page = 0;
    }

    // anvi-server uses iframes for prettier urls, links need to be open _top
    var target_str = '';

    if (self != top) {
        target_str = 'target="_top"';
    }

    $('#searchItemDialog .search-results').empty();

    $.ajax({
            type: 'POST',
            cache: false,
            url: '/data/search_items',
            data: {'search-query': search_query, 'page': page},
            success: function(data) {
                page = parseInt(data['page']);
                search_query = data['search-query']
                let total_page = parseInt(data['total_page']);

                let results = data['results'];
                let results_html = '';

                for (let i=0; i < results.length; i++) {
                    let item_name = results[i];
                    let item_name_pretty = item_name;

                    if (search_query.length > 0) {
                        let begin = item_name.toLowerCase().indexOf(search_query.toLowerCase());
                        item_name_pretty = [item_name.slice(0, begin),
                                           '<mark>',
                                           item_name.slice(begin, begin + search_query.length),
                                           '</mark>',
                                           item_name.slice(begin + search_query.length, item_name.length)
                                           ].join("");

                    }

                    let link = '<a onclick="localStorage.state = JSON.stringify(state);" href="' + generate_inspect_link({'type': inspect_mode, 'item_name': item_name, 'show_snvs': state['snvs_enabled']}) +'" '+target_str+'>' + item_name_pretty + '</a>';
                    results_html += link + '<br />';

                }

                results_html += '<br /><br /><center>';

                if (results.length > 0) {
                    if (page > 0) {
                        results_html += `<a href="#" onclick="search_items('${search_query}', ${page-1});">&lt;&lt;&lt; prev</a> | `;
                    }

                    results_html += " page " + (page + 1) + " of " + total_page;

                    if (page + 1 < total_page) {
                        results_html += ` | <a href="#" onclick="search_items('${search_query}', ${page+1});"> next &gt;&gt;&gt;</a>`;
                    }
                }
                else
                {
                    results_html+="<b>No results found.</b>";
                }

                results_html += '</center>';

                $('#searchItemDialog .search-results').append(results_html);
            }
        });
}

function toggleSettingsPanel() {
    $('#settings-panel').toggle();

    if ($('#settings-panel').is(':visible')) {
        $('#toggle-panel-settings').addClass('toggle-panel-settings-pos');
        $('#toggle-panel-settings-inner').html('&#9658;');
    } else {
        $('#toggle-panel-settings').removeClass('toggle-panel-settings-pos');
        $('#toggle-panel-settings-inner').html('&#9664;');
    }
}

function showLoadStateWindow()
{
    $.ajax({
        type: 'GET',
        cache: false,
        url: '/state/all',
        success: function(state_list) {
            $('#loadState_list').empty();

            for (let state_name in state_list) {
                $('#loadState_list').append('<option lastmodified="' + state_list[state_name]['last_modified'] + '">' + state_name + '</option>');
            }

            $('#modLoadState').modal('show');
        }
    });
}

function showSaveStateWindow()
{
    $.ajax({
        type: 'GET',
        cache: false,
        url: '/state/all',
        success: function(state_list) {
            $('#saveState_list').empty();

            for (let state_name in state_list) {
                var _select = "";
                if (state_name == current_state_name)
                {
                    _select = ' selected="selected"';
                }
                $('#saveState_list').append('<option ' + _select + '>' + state_name + '</option>');
            }

            $('#modSaveState').modal('show');
            if ($('#saveState_list').val() === null) {
                $('#saveState_name').val('default');
            } else {
                $('#saveState_list').trigger('change');
            }
        }
    });
}

function loadState()
{
    var defer = $.Deferred();
    $('#modLoadState').modal('hide');
    if ($('#loadState_list').val() == null) {
        defer.reject();
        return;
    }

    var state_name = $('#loadState_list').val();
    waitingDialog.show('Requesting state data from the server ...',
        {
            dialogSize: 'sm',
            onHide: function() {
                defer.resolve();
            },
            onShow: function() {
                $.ajax({
                        type: 'GET',
                        cache: false,
                        url: '/state/get/' + state_name,
                        success: function(response) {
                            try{
                                clusteringData = response[1]['data'];
                                loadOrderingAdditionalData(response[1]);
                                processState(state_name, response[0]);
                            }catch(e){
                                console.error("Exception thrown", e.stack);
                                toastr.error('Failed to parse state data, ' + e);
                                defer.reject();
                                return;
                            }
                            waitingDialog.hide();
                        }
                    });
            },
        }
    );

    return defer.promise();
}

function loadOrderingAdditionalData(order) {
    collapsedNodes = [];

    if (order.hasOwnProperty('additional')) {
        let orders_additional = order['additional'];

        try {
            // Additional data may arrive as JSON, a JSON-encoded string, or double-encoded
            while (typeof orders_additional === 'string') {
                orders_additional = JSON.parse(orders_additional);
            }
        } catch (error) {
            console.warn('Failed to parse additional order data', error, orders_additional);
            orders_additional = {};
        }

        if (orders_additional && orders_additional.hasOwnProperty('collapsedNodes')) {
            collapsedNodes = orders_additional['collapsedNodes'];
        }
    }

    if (typeof refreshCollapsedNodesTable === 'function') {
        refreshCollapsedNodesTable();
    }
}

function saveState()
{
    var name = $('#saveState_name').val();

    if (name.length==0) {
        $('#saveState_name').focus();
        return;
    }

    var state_exists = false;

    $.ajax({
        type: 'GET',
        cache: false,
        async: false,
        url: '/state/all',
        success: function(state_list) {
            for (let state_name in state_list) {
                if (state_name == name)
                {
                    state_exists = true;
                }
            }

        }
    });

    if (state_exists && !confirm('"' + name + '" already exist, do you want to overwrite it?')) {
        return;
    }

    $.ajax({
        type: 'POST',
        cache: false,
        url: '/state/save/' + name,
        data: {
            'content': JSON.stringify(serializeSettings(), null, 4)
        },
        success: function(response) {
            if (typeof response != 'object') {
                response = JSON.parse(response);
            }

            if (response['status_code']==0)
            {
                toastr.error("Failed, Interface running in read only mode.");
            }
            else if (response['status_code']==1)
            {
                // successfull
                $('#modSaveState').modal('hide');

                current_state_name = name;
                toastr.success("State '" + current_state_name + "' successfully saved.");
                toastr.info("Now loading saved state '" + current_state_name + "' into current session.");
                processState(current_state_name, serializeSettings())
            }
        }
    });
}

 /*
  *  This function takes the state passed from the main interface and
  *  updates only the function colors and indel variables.
  */
function processState(state_name, state) {
    // set color defaults
    if(!state['source-colors']) state['source-colors'] = default_source_colors;
    for(fn of getFunctionalAnnotations()) {
      let prop = fn.toLowerCase() + '-colors';
      if(!state[prop]) state[prop] = getCustomColorDict(fn);
    }

    if(JSON.parse(localStorage.state) && JSON.parse(localStorage.state)['gene-fn-db']) {
      state['gene-fn-db'] = JSON.parse(localStorage.state)['gene-fn-db'];
    } else {
      state['gene-fn-db'] = 'Source';
    }
    $('#gene_color_order').val(state['gene-fn-db']);

    generateFunctionColorTable(state[state['gene-fn-db'].toLowerCase() + '-colors'], state['gene-fn-db'], highlight_genes=state['highlight-genes'], show_cags_in_split);
    this.state = state;

    if(!state['highlight-genes']) {
      state['highlight-genes'] = {};
    }
    if(!state['show_highlights']) state['show_highlights'] = true;

    // define arrow markers for highlighted gene ids
    defineArrowMarkers(null, cags=Object.keys(state['highlight-genes']), noneMarker=false);
    redrawArrows();

    if(state['show_indels']) {
      if(!state.hasOwnProperty('min-indel-coverage')) state['min-indel-coverage'] = 0;
      if(!state.hasOwnProperty('show_insertion_size_whiskers')) state['show_insertion_size_whiskers'] = true;
      if(!state.hasOwnProperty('min-insertion-length-whisker')) state['min-insertion-length-whisker'] = 50;
      $('#toggle_insertion_size_whiskers_box').attr("checked", state['show_insertion_size_whiskers']);
      $('#minInsertionLengthWhiskerInput').val(state['min-insertion-length-whisker']);
      //$('#minIndelInput').val(0);
    }

    if(state.hasOwnProperty('show_snvs')){
      $('#toggle_snv_box').attr("checked", state['show_snvs']);
    }

    if(state.hasOwnProperty('show_indels')){
      $('#toggle_indel_box').attr("checked", state['show_indels']);
    }

    if(state.hasOwnProperty('snv_scale_bottom')){
      $("#snv_scale_box").attr("checked", state['snv_scale_bottom']);
    }

    if(state.hasOwnProperty('snv_scale_dir_up')){
      $("#scale_dir_box").attr("checked", state['snv_scale_dir_up']);
    }

    if(state.hasOwnProperty('fixed-y-scale')){
      $('#fixed_ys_box').attr("checked", state['fixed-y-scale']);
    }

    if(state.hasOwnProperty('show_identity_histograms')){
      $('#toggle_identity_histograms_box').prop("checked", Boolean(state['show_identity_histograms']));
    }

    if(state.hasOwnProperty('smooth_identity_histograms')){
      $('#toggle_identity_histograms_smooth_box').prop("checked", Boolean(state['smooth_identity_histograms']));
    }

    state['state-name'] = current_state_name = state_name;

    toastr.success("State '" + current_state_name + "' successfully loaded.");
}

 /*
  *  This function saves only function colors to the state passed
  *  from the main interface.
  */
function serializeSettings() {
    var state = this.state;

    if(!isEmpty(state['highlight-genes'])) {
      Object.keys(state['highlight-genes']).forEach(function(gene_id){
        state['highlight-genes'][gene_id] = $('#picker_' + gene_id).attr('color');
      });
    }

    state['show_insertion_size_whiskers'] = $("#toggle_insertion_size_whiskers_box").is(":checked");
    state['min-insertion-length-whisker'] = $("#minInsertionLengthWhiskerInput").val();
    state['show_identity_histograms'] = $("#toggle_identity_histograms_box").is(":checked");
    state['smooth_identity_histograms'] = $("#toggle_identity_histograms_smooth_box").is(":checked");
    //state['min-indel-coverage'] = $("#minIndelInput").val();

    return state;
}

function createCharts(state){
    /* Adapted from Tyler Craft's Multiple area charts with D3.js article:
    http://tympanus.net/codrops/2012/08/29/multiple-area-charts-with-d3-js/  */
    $('#chart-container, #context-container, #highlight-boxes, #sample-titles').empty();
    indel_sequences = {};
    indel_sequence_counter = 0;

    if (state['current-view'] == "single"){
        // if we are working with a non-merged single profile, we need to do some ugly hacks here,
        // simply because the sample name does not appear among 'layers' found in the state variable.
        layers_ordered = layers;
        state['layers'][layers[0]] = state['layers']['mean_coverage'];
    } else if (state['current-view'] == "blank_view") {
        layers_ordered = layers;
        state['layers'][layers[0]] = state['layers']['length'];
    } else {
        if (state && Array.isArray(state['layer-order'])) {
            layers_ordered = state['layer-order'].filter(function (value) {
                return layers.indexOf(value) > -1;
            });
        } else {
            layers_ordered = [];
        }
    }

    if (state && state['layers']) {
    } else {
        return;
    }

    visible_layers = 0;
    for (i in layers_ordered)
    {
      var layer_id = layers_ordered[i];

      if (parseFloat(state['layers'][layer_id]['height']) > 0)
        visible_layers++;
    }

    var margin = {top: 20, right: 50, bottom: 150, left: 50};
    var width = VIEWER_WIDTH * .80;
    chart_margin = margin;
    chart_content_width = width;
    var chartHeight = 200;
    var height = ((chartHeight + 10) * visible_layers);
    curr_height = height + 10;
    var contextHeight = 50;
    var contextWidth = width;

    var histogram_panel_width = showIdentityHistograms() ? getIdentityHistogramPanelWidth() : 0;

    var svg = d3.select("#chart-container").append("svg")
            .attr("width", width + margin.left + margin.right)
            .attr("height", (height + margin.top + margin.bottom));

    $('#chart-container').css("width", (width + 150) + "px");
    $('#chart-container').css("height", height + "px");

    $('#SNV-boxes').empty();
    var snvBoxesSvg = d3.select("#SNV-boxes").append("svg")
                            .attr("id", "SNVBoxesSvg")
                            .attr("width", width + margin.left + margin.right)
                            .attr("height", height + margin.top);
    $('#SNV-boxes').css("width", (width + 150) + "px");
    $('#SNV-boxes').css("height", height + "px");
    $('#SNV-boxes').css("top", (margin.top - 20) + "px");

    var samplesSvg = d3.select("#sample-titles").append("svg")
                            .attr("id", "samplesSvg")
                            .attr("width", width + margin.left + margin.right)
                            .attr("height", height + margin.top);
    $('#sample-titles').css("top", (margin.top - 20) + "px");

    charts = [];

    var layersCount = layers.length;

    info("Plotting coverage");
    coverage.forEach(function(d) {
        for (var prop in d) {
            if (d.hasOwnProperty(prop)) {
                d[prop] = parseFloat(d[prop]);
            }
        }
    });

    var max_coverage_values;
    var has_max_coverage_values = (typeof sessionStorage.max_coverage !== 'undefined');
    if (has_max_coverage_values) {
        max_coverage_values = JSON.parse(sessionStorage.max_coverage);
    }

    let gc_content_array = [];
    let gc_overlay_color = '#00FF00';
    let gc_content_window_size = 100;
    let gc_content_step_size = 10;

    info("Parsing GC overlay settings");
    if (typeof sessionStorage.gc_overlay_settings !== 'undefined') {
        let gc_overlay_settings = JSON.parse(sessionStorage.gc_overlay_settings);
        gc_content_window_size = parseInt(gc_overlay_settings['gc_window_size']);
        gc_content_step_size = parseInt(gc_overlay_settings['gc_step_size']);
        gc_content_array = computeGCContent(gc_content_window_size, gc_content_step_size);
        gc_overlay_color = gc_overlay_settings['gc_overlay_color'];
    }

    info("Drawing layers");
    var j=0;
    for(var i = 0; i < layersCount; i++){
        var layer_index = layers.indexOf(layers_ordered[i]);

        if (parseFloat(state['layers'][layers_ordered[i]]['height']) == 0 || state['layers'][layers_ordered[i]]['visible'] === false) {
            continue;
        }

        charts.push(new Chart({
                        name: layers[layer_index],
                        coverage: coverage[layer_index],
                        max_coverage: (has_max_coverage_values) ? max_coverage_values[j] : 0,
                        variability_a: variability[layer_index][0],
                        variability_b: variability[layer_index][1],
                        variability_c: variability[layer_index][2],
                        variability_d: variability[layer_index][3],
                        competing_nucleotides: competing_nucleotides[layer_index],
                        indels: indels[layer_index],
                        identity_histogram: showIdentityHistograms() ? {'counts': identity_histograms['histograms'][layer_index],
                                                                        'smoothed_counts': identity_histograms['smoothed_histograms'][layer_index],
                                                                        'num_below_min': identity_histograms['num_below_min'][layer_index]} : null,
                        identity_histogram_width: histogram_panel_width,
                        gc_content: gc_content_array,
                        'gc_content_window_size': gc_content_window_size,
                        'gc_content_step_size': gc_content_step_size,
                        'gc_overlay_color': gc_overlay_color,
                        id: j++,
                        width: width,
                        height: chartHeight,
                        maxVariability: maxVariability,
                        maxCountOverCoverage: maxCountOverCoverage,
                        svg: svg,
                        snv_svg: snvBoxesSvg,
                        samples_svg: samplesSvg,
                        margin: margin,
                        showBottomAxis: (j == visible_layers - 1),
                        color: state['layers'][layers[layer_index]]['color']
                }));

    }

    contextSvg = d3.select("#context-container").append("svg")
            .attr("width", width + margin.left + margin.right)
            .attr("height", 150);

    highlightBoxes = d3.select("#highlight-boxes").append("svg")
                                                  .attr("id", "highlightBoxesSvg")
                                                  .attr("width", width + margin.left + margin.right)
                                                  .attr("height", height);
    $('#highlight-boxes').css("width", (width + 150) + "px");

    var defs = contextSvg.append('svg:defs')
                         .attr('id', 'contextSvgDefs');

    contextSvg.append("rect")
       .attr("id", "gene-chart")
       .attr("width", width)
       .attr("height", "60px")
       .attr("fill", "black")
       .attr("fill-opacity", "0.2")
       .attr('transform', 'translate(50, 10)');


    for(fn of getFunctionalAnnotations()) {
      defineArrowMarkers(fn);
    }
    defineArrowMarkers("Source");
    defineArrowMarkers(null, cags=Object.keys(state['highlight-genes']), noneMarker=false);

    $('#context-container').css("width", (width + 150) + "px");

    /* Context down below */
    try {
      var contextXScale = d3.scale.linear().range([0, contextWidth]).domain(charts[0].xScale.domain());
    } catch (e) {
      if (e instanceof TypeError) {
        toastr.error("The height of all your read recruitment items are zero - anvio cant draw a split with this! Please add some height to one of your read recruitment item!", "",
        { 'timeOut': '0', 'extendedTimeOut': '0' });
      } else {
        throw e;
      }
    }
    var contextAxis = d3.svg.axis()
                .scale(contextXScale)
                .tickSize(contextHeight);

    var contextArea = d3.svg.area()
                .interpolate("monotone")
                .x(function(d) { return contextXScale(d); })
                .y0(contextHeight)
                .y1(0);

    brush = d3.svg.brush()
                .x(contextXScale)
                .on("brushend", onBrush);

    var context = contextSvg.append("g")
                .attr("id", "context-chart")
                .attr("class","context")
                .attr("transform", "translate(" + (margin.left) + ", 80)");

    context.append("g")
                .attr("class", "x axis top noselect")
                .attr("transform", "translate(0,0)")
                .call(contextAxis)

    context.append("g")
                .attr("class", "x brush")
                .call(brush)
                .selectAll("rect")
                .attr("y", 0)
                .attr("height", contextHeight);

    $('#brush_start').val(contextXScale.domain()[0]);
    $('#brush_end').val(contextXScale.domain()[1]);

    if(show_nucleotides) display_nucleotides();
    if(state['show_highlights']) drawHighlightBoxes();

    function onBrush(){
        /* this will return a date range to pass into the chart object */
        var b = brush.empty() ? contextXScale.domain() : brush.extent();

        if (brush.empty()) {
            $('.btn-selection-sequence').addClass('disabled').prop('disabled', true);
        } else {
            $('.btn-selection-sequence').removeClass('disabled').prop('disabled', false);
        }

        b = [Math.floor(b[0]), Math.floor(b[1])];

        $('#brush_start').val(b[0]);
        $('#brush_end').val(b[1]);

        // rescale nucleotide display
        if(show_nucleotides) display_nucleotides();

        // highlight bars as % of page width without nucleotide display
        if($("#DNA_sequence").length == 0) drawHighlightBoxes();

        for(var i = 0; i < layersCount; i++){
            charts[i].showOnly(b);
        }
        resetArrowMarkers();
        drawArrows(b[0], b[1], $('#gene_color_order').val(), gene_offset_y, Object.keys(state['highlight-genes']));
    }

    drawArrows(0, charts[0].xScale.domain()[1], $('#gene_color_order').val(), gene_offset_y, Object.keys(state['highlight-genes']));
}


function Chart(options){
    this.coverage = options.coverage;
    this.max_coverage = options.max_coverage;
    this.variability_a = options.variability_a;
    this.variability_b = options.variability_b;
    this.variability_c = options.variability_c;
    this.variability_d = options.variability_d;
    this.competing_nucleotides = options.competing_nucleotides;
    this.indels = options.indels;
    this.identity_histogram = options.identity_histogram;
    this.identity_histogram_width = options.identity_histogram_width;
    this.gc_content = options.gc_content;
    this.gc_content_window_size = options.gc_content_window_size;
    this.gc_content_step_size = options.gc_content_step_size;
    this.gc_overlay_color = options.gc_overlay_color;
    this.width = options.width;
    this.height = options.height;
    this.maxVariability = options.maxVariability;
    this.maxCountOverCoverage = options.maxCountOverCoverage;
    this.svg = options.svg;
    this.snv_svg = options.snv_svg;
    this.samples_svg = options.samples_svg;
    this.id = options.id;
    this.name = options.name;
    this.margin = options.margin;
    this.showBottomAxis = options.showBottomAxis;
    this.color = options.color;

    var localName = this.name;
    var num_data_points = this.variability_a.length;

    var left_redirect = '<a class="split-page-icon" onclick="localStorage.state = JSON.stringify(state);" href="' + generate_inspect_link({'type': inspect_mode, 'item_name': previous_contig_name, 'show_snvs': state['snvs_enabled']}) + "#" + this.name.toLowerCase() + '"> << </a>';
    var right_redirect = '<a class="split-page-icon" onclick="localStorage.state = JSON.stringify(state);" href="' + generate_inspect_link({'type': inspect_mode, 'item_name': next_contig_name, 'show_snvs': state['snvs_enabled']}) + "#" + this.name.toLowerCase() +'"> >> </a>';

    $(document).ready(function() {
      scrollToTargetWithDelay();
    });

    // Function to scroll to the target element specified in the URL hash with a delay
    function scrollToTargetWithDelay() {
      // Delay for 500ms to ensure the DOM is fully loaded
      setTimeout(scrollToTarget, 500);
    }

    // Function to scroll to the target element specified in the URL hash
    function scrollToTarget() {
      var targetId = window.location.hash.substring(1);
      var targetElement = document.getElementById(targetId);
      if (targetElement) {
        $('html, body').animate({ scrollTop: $(targetElement).offset().top }, 'slow');
      } else {
        // Use MutationObserver to observe changes in the DOM
        var observer = new MutationObserver(function(mutations) {
          mutations.forEach(function(mutation) {
            if (mutation.type === 'childList') {
              var newTargetElement = document.getElementById(targetId);
              if (newTargetElement) {
                $('html, body').animate({ scrollTop: $(newTargetElement).offset().top }, 500);
                observer.disconnect(); // Stop observing once the target element is found
              }
            }
          });
        });

        // Start observing the body for changes
        observer.observe(document.body, { childList: true, subtree: true });
      }
    }

    this.xScale = d3.scale.linear()
                            .range([0, this.width])
                            .domain([0, this.coverage.length]);


    let cov_min_max = GetMaxMin(this.coverage);
    this.minCoverage = cov_min_max['Min'];
    this.maxCoverage = cov_min_max['Max'];

    // this.max_coverage comes from options, 0 means not available
    if (this.max_coverage == 0) {
        this.maxCoverageForyScale = Math.max(20, this.maxCoverage);
    } else {
        this.maxCoverageForyScale = this.max_coverage;
    }

    let gc_min_max = GetMaxMin(this.gc_content);
    this.maxGCContent = gc_min_max['Min'];
    this.minGCContent = gc_min_max['Max'];

    let yScaleMax = state['fixed-y-scale'] ? 1 : Math.max(this.maxVariability, this.maxCountOverCoverage);

    this.yScale = d3.scale.linear()
                            .range([this.height,0])
                            .domain([0,this.maxCoverageForyScale]);

    this.yScaleLine = d3.scale.linear()
                            .range([this.height, 0])
                            .domain([0, yScaleMax]);

    yScaleLineReverse = d3.scale.linear()
                            .range([0, this.height])
                            .domain([0, yScaleMax]);

    this.yScaleGC = d3.scale.linear()
                            .range([this.yScale(this.minCoverage),
                                   (this.maxCoverage < this.maxCoverageForyScale) ? this.yScale(this.maxCoverage) : 0])
                            .domain([this.minGCContent, this.maxGCContent]);

    var xS = this.xScale;
    var yS = this.yScale;
    var chart_width = this.width;
    var ySL_SNV = state['snv_scale_bottom'] ?  this.yScaleLine : yScaleLineReverse;
    var ySL_indel = state['snv_scale_bottom'] ? yScaleLineReverse : this.yScaleLine;
    var ySL_axis = (state['show_indels'] && !state['show_snvs']) ? ySL_indel : (state['snv_scale_dir_up'] ? this.yScaleLine : yScaleLineReverse);
    var yGC = this.yScaleGC;
    this.ySL_indel = ySL_indel;

    this.area = d3.svg.area()
                            .x(function(d, i) { return xS(1+i); })
                            .y0(this.height)
                            .y1(function(d) { return (yS(d) < 0) ? 0 : yS(d); });
    if(indels_enabled) {
      this.line = d3.svg.line()
                              .x(function(d, i) { return xS(1+i)+4; })
                              .y(function(d, i) { if(i == 0) return ySL_indel(0); if(i == num_data_points - 1) return ySL_indel(0); return ySL_indel(d); })
                              .interpolate('step-before');
    }

    this.reverseLine = d3.svg.line()
                            .x(function(d, i) { return xS(1+i); })
                            .y(function(d, i) { if(i == 0) return ySL_SNV(0); if(i == num_data_points - 1) return ySL_SNV(0); return ySL_SNV(d); })
                            .interpolate('step-before');


    // .x() needs to stay as a arrow function, it has reference to scope.
    this.gc_line = d3.svg.line()
                            .x((d, i) => { return xS((this.gc_content_window_size / 2) + ((1+i) * this.gc_content_step_size)); })
                            .y(function(d) { return (yGC(d) < 0) ? 0 : yGC(d); });

    /*
        Assign it a class so we can assign a fill color
        And position it on the page
    */
    this.chartContainer = this.svg.append("g")
                        .attr('class',this.name.toLowerCase())
                        .attr("transform", "translate(" + this.margin.left + "," + (this.margin.top + (this.height * this.id) + (10 * this.id)) + ")");

    this.lineContainer = this.svg.append("g")
                        .attr('class',this.name.toLowerCase())
                        .attr("transform", "translate(" + this.margin.left + "," + (this.margin.top + (this.height * this.id) + (10 * this.id)) + ")");

    this.textContainer = this.snv_svg.append("g")
                        .attr('class',this.name.toLowerCase())
                        .attr("transform", "translate(" + this.margin.left + "," + (this.margin.top + (this.height * this.id) + (10 * this.id)) + ")");

    this.insertionWhiskerContainer = this.snv_svg.append("g")
                              .attr('class',this.name.toLowerCase())
                              .attr("transform", "translate(" + this.margin.left + "," + (this.margin.top + (this.height * this.id) + (10 * this.id)) + ")");

    this.textContainerIndels = this.snv_svg.append("g")
                              .attr('class',this.name.toLowerCase())
                              .attr("transform", "translate(" + this.margin.left + "," + (this.margin.top + (this.height * this.id) + (10 * this.id)) + ")");

    this.sampleTextContainer = this.samples_svg.append("g")
                              .attr('class',this.name.toLowerCase())
                              .attr('id', this.name.toLowerCase())
                              .attr("xmlns", "http://www.w3.org/2000/svg")
                              .attr("transform", "translate(" + this.margin.left + "," + (this.margin.top + (this.height * this.id) + (10 * this.id)) + ")");

    this.gcContainer   = this.svg.append("g")
                        .attr('class',this.name.toLowerCase())
                        .attr("transform", "translate(" + this.margin.left + "," + (this.margin.top + (this.height * this.id) + (10 * this.id)) + ")");

    /* Add both into the page */
    this.chartContainer.append("path")
                              .data([this.coverage])
                              .attr("class", "chart")
                              .style("fill", this.color)
                              .style("fill-opacity", "0.5")
                              .attr("d", this.area);

    this.gcContainer.append("path")
                      .data([this.gc_content])
                      .attr("class", "line")
                      .style("stroke", this.gc_overlay_color)
                      .style("stroke-width", "1")
                      .style("fill", "none")
                      .attr("d", this.gc_line);

    if (state['show_snvs']) {
        this.lineContainer.append("path")
            .data([this.variability_b])
            .attr("class", "line")
            .attr("name", "first_pos")
            .style("fill", '#990000')
            .attr("d", this.reverseLine);

        this.lineContainer.append("path")
            .data([this.variability_c])
            .attr("class", "line")
            .attr("name", "second_pos")
            .style("fill", '#990000')
            .attr("d", this.reverseLine);

        this.lineContainer.append("path")
            .data([this.variability_d])
            .attr("class", "line")
            .attr("name", "third_pos")
            .style("fill", '#004400')
            .attr("d", this.reverseLine);

        this.lineContainer.append("path")
            .data([this.variability_a])
            .attr("class", "line")
            .attr("name", "outside_gene")
            .style("stroke", '#666666')
            .style("stroke-width", "0.2")
            .attr("d", this.reverseLine);

        info("Drawing SNV markers");
        this.textContainer.selectAll("text")
                                .data(d3.entries(this.competing_nucleotides))
                                .enter()
                                .append("text")
                                .attr("class", "SNV_text")
                                .attr("x", function (d) { return xS(0.5+parseInt(d.key)); })
                                .attr("y", function (d) { return ySL_SNV(0) > 0 ? ySL_SNV(0) - 10 : ySL_SNV(0); })
                                .attr("writing-mode", "tb")
                                .attr("font-size", "5px")
                                .attr("glyph-orientation-vertical", "0")
                                .attr("style", "cursor:pointer;")
                                .attr("paint-order", "stroke")
                                .attr("stroke", "#FFFFFF")
                                .attr("stroke-width", "1px")
                                .attr("fill", function (d){ return get_comp_nt_color(d.value['competing_nts']); })
                                .attr('data-content', function(d) {
                                    return '<span class="popover-close-button" onclick="$(this).closest(\'.popover\').popover(\'hide\');"></span> \
                                            <h3>Content</h3> \
                                            <table class="table table-striped" style="width: 100%; text-align: center; font-size: 12px;"> \
                                                <tr><td>Position in split</td><td>' + ((gene_mode) ? d.value['pos_in_split'] : d.value['pos']) +'</td></tr> \
                                                <tr><td>Position in contig</td><td>' + d.value['pos_in_contig'] +'</td></tr> \
                                                <tr><td>Reference</td><td>' + d.value['reference'] +'</td></tr> \
                                                <tr><td>Consensus</td><td>' + d.value['consensus'] +'</td></tr> \
                                                <tr><td>Departure from reference</td><td>' + d.value['departure_from_reference'].toFixed(4) +'</td></tr> \
                                                <tr><td>Departure from consensus</td><td>' + d.value['departure_from_consensus'].toFixed(4) +'</td></tr> \
                                                <tr><td>Competing nucleotides</td><td>' + d.value['competing_nts'] +'</td></tr> \
                                                <tr><td>Corresponding gene call</td><td>' + ((d.value['corresponding_gene_call'] == -1) ? 'No gene or in partial gene': d.value['corresponding_gene_call']) +'</td></tr> \
                                                <tr><td>Codon order in gene</td><td>' + ((d.value['codon_order_in_gene'] == -1) ? 'No gene or in noncoding gene': d.value['codon_order_in_gene']) +'</td></tr> \
                                                <tr><td>Base position in codon</td><td>' + ((d.value['base_pos_in_codon'] == 0) ? 'No gene or in noncoding gene': d.value['base_pos_in_codon']) +'</td></tr> \
                                                <tr><td>Coverage</td><td>' + d.value['coverage'] +'</td></tr> \
                                            </table> \
                                            <h3>Counts</h3> \
                                            <table class="table table-striped" style="width: 100%; text-align: center; font-size: 12px;"> \
                                                <tr><td>A</td><td>' + d.value['A'] +'</td></tr> \
                                                <tr><td>T</td><td>' + d.value['T'] +'</td></tr> \
                                                <tr><td>G</td><td>' + d.value['G'] +'</td></tr> \
                                                <tr><td>C</td><td>' + d.value['C'] +'</td></tr> \
                                                <tr><td>N</td><td>' + d.value['N'] +'</td></tr> \
                                            </table>';
                                })
                                .attr('data-toggle', 'popover')
                                .text(function (d) {
                                    return d.value['competing_nts'];
                                });
    }

    if(state['show_indels']) {
      // save new dict where coverage vals < <VAL> are removed
      /*var f_indels = this.indels;
      f_indels.forEach((item, i) => { //foreachdoesnt work for dicts...
        Object.keys(item).forEach((j) => {
          if(item[j].coverage < 0) f_indels[i][j].coverage = 0;
        });

        //f_indels = Object.keys(item).reduce(function(f_indels,key){ if(item[key].coverage < 0) filtered[key] = 0; return f_indels; })
      });*/

      this.indel_coverage = [];
      this.indel_coverage.length = this.coverage.length;
      this.indel_coverage.fill(0);
      /* dictionary to hold data for positions with multiple indels */
      var mult_indels = {};
      d3.entries(this.indels).forEach(obj => {
        if(this.indel_coverage[obj.value['pos']] != 0) {
          this.indel_coverage[obj.value['pos']] += (obj.value['count']/obj.value['coverage']);

          var new_table = get_indel_popover_html(obj.value);

          if(mult_indels[obj.value['pos']]) {
            mult_indels[obj.value['pos']][0]++;
            mult_indels[obj.value['pos']][1] += new_table;
            mult_indels[obj.value['pos']][2] = mult_indels[obj.value['pos']][2] > obj.value['length'] ? mult_indels[obj.value['pos']][2] : obj.value['length'];
          } else {
            var initialKey = Object.keys(this.indels).find(key => this.indels[key]['pos'] === obj.value['pos']);
            var init_indel = this.indels[initialKey];
            init_table = get_indel_popover_html(init_indel);

            mult_indels[obj.value['pos']] = [];
            mult_indels[obj.value['pos']][0] = 2;
            mult_indels[obj.value['pos']][1] = init_table + new_table;
            mult_indels[obj.value['pos']][2] = init_indel['length'] > obj.value['length'] ? init_indel['length'] : obj.value['length'];
          }

        } else {
          this.indel_coverage[obj.value['pos']] = (obj.value['count']/obj.value['coverage'] < 1) ? (obj.value['count']/obj.value['coverage']) : 1;
        }
      });

      for (pos in mult_indels) {
        this.indel_coverage[pos] = this.indel_coverage[pos] / mult_indels[pos][0];
      }

      var indel_stems = d3.entries(this.indels);

      this.insertionWhiskerContainer.selectAll(".insertion_size_whisker_stem")
                                .data(indel_stems)
                                .enter()
                                .append("line")
                                .attr("class", "insertion_size_whisker_stem")
                                .attr("x1", function (d) { return xS(0.5+d.value['pos']); })
                                .attr("x2", function (d) { return xS(0.5+d.value['pos']); })
                                .attr("y1", function (d) { return ySL_indel(0); })
                                .attr("y2", function (d) { return ySL_indel(Math.min(d.value['count']/d.value['coverage'], 1)); })
                                .attr("stroke", "#4b0055")
                                .attr("stroke-width", "1")
                                .attr("stroke-opacity", "0.85")
                                .attr("pointer-events", "none");

      if(state['show_insertion_size_whiskers']) {
        var min_insertion_length_whisker = parseInt(state['min-insertion-length-whisker']);
        if(isNaN(min_insertion_length_whisker) || min_insertion_length_whisker < 0) min_insertion_length_whisker = 50;

        var insertion_size_whiskers = d3.entries(this.indels).filter(function(d) {
          return d.value['type'] == 'INS' && d.value['length'] >= min_insertion_length_whisker;
        });

        this.insertionWhiskerContainer.selectAll(".insertion_size_whisker_cap")
                                  .data(insertion_size_whiskers)
                                  .enter()
                                  .append("line")
                                  .attr("class", "insertion_size_whisker_cap")
                                  .attr("x1", function (d) { return Math.max(0, Math.min(chart_width, xS(0.5+d.value['pos']-(d.value['length']/2)))); })
                                  .attr("x2", function (d) { return Math.max(0, Math.min(chart_width, xS(0.5+d.value['pos']+(d.value['length']/2)))); })
                                  .attr("y1", function (d) { return ySL_indel(Math.min(d.value['count']/d.value['coverage'], 1)); })
                                  .attr("y2", function (d) { return ySL_indel(Math.min(d.value['count']/d.value['coverage'], 1)); })
                                  .attr("stroke", "#4b0055")
                                  .attr("stroke-width", "1")
                                  .attr("stroke-opacity", "0.85")
                                  .attr("pointer-events", "none");
      }

      // the region a deletion removes, cut at the edges of the chart: a deletion may start in an earlier split,
      // or extend beyond the end of this one
      var deletion_spans = d3.entries(this.indels).filter(function(d) {
        return d.value['type'] == 'DEL' && d.value.hasOwnProperty('span_start');
      });

      this.insertionWhiskerContainer.selectAll(".deletion_span")
                                .data(deletion_spans)
                                .enter()
                                .append("line")
                                .attr("class", "deletion_span")
                                .attr("x1", function (d) { return Math.max(0, Math.min(chart_width, xS(d.value['span_start']))); })
                                .attr("x2", function (d) { return Math.max(0, Math.min(chart_width, xS(d.value['span_end']))); })
                                .attr("y1", function (d) { return ySL_indel(Math.min(d.value['count']/d.value['coverage'], 1)); })
                                .attr("y2", function (d) { return ySL_indel(Math.min(d.value['count']/d.value['coverage'], 1)); })
                                .attr("stroke", "#4b0055")
                                .attr("stroke-width", "1")
                                .attr("stroke-dasharray", "4,2")
                                .attr("stroke-opacity", "0.85")
                                .attr("pointer-events", "none");

      // add text to text container based on type, and data-content based on other variables
      info("Drawing indel markers");
      this.textContainerIndels.selectAll("text")
                              .data(d3.entries(this.indels))
                              .enter()
                              .append("text")
                              //.filter(function(d){ return d.value['coverage'] >= state['min-indel-coverage']})
                              .attr("class", "indels_text")
                              .attr("x", function (d) { return xS(0.5+d.value['pos']); })
                              .attr("y", function (d) { return ySL_indel(0); })
                              .attr("font-size", "14px")
                              .attr("style", "cursor:pointer;")
                              .attr("fill", "#CCCC00")
                              .attr('data-content', function(d) {
                                  if(d.value['pos'] in mult_indels) {
                                    return mult_indels[d.value['pos']][1];
                                  }

                                  return get_indel_popover_html(d.value);
                              })
                              .attr('data-toggle', 'popover')
                              .text(function (d) {
                                  if(d.value['pos'] in mult_indels) return 'x';
                                  return d.value['type'] == 'INS' ? '+' : '-';
                              });
    }



    this.xAxisTop = d3.svg.axis().scale(this.xScale).orient("top");

    if(this.id == 0){
        this.chartContainer.append("g")
                    .attr("class", "x axis top noselect")
                    .attr("transform", "translate(0,0)")
                    .call(this.xAxisTop);
    }


    this.yAxis = d3.svg.axis().scale(this.yScale).orient("left").ticks(5);
    this.yAxisLine = d3.svg.axis().scale(ySL_axis).orient("right").ticks(5);

    this.chartContainer.append("g")
                   .attr("class", "y axis noselect")
                   .attr("transform", "translate(-10,0)")
                   .call(this.yAxis);

    if(state['show_snvs'] || state['show_indels']) {
      this.lineContainer.append("g")
                     .attr("class", "y axis noselect")
                     .attr("transform", "translate(" + (this.width + 15) + ",0)")
                     .call(this.yAxisLine);
    }

    this.sampleTextContainer.append("text")
                   .attr("class","sample-title")
                   .attr("transform", "translate(0,20)")
                   .html(left_redirect + this.name + right_redirect);

    if (this.identity_histogram) {
        this.drawIdentityHistogram();
    }
}


Chart.prototype.drawIdentityHistogram = function() {
    /* Draws the read percent identity histogram of this sample as an inset at the bottom-right corner of
       its coverage plot. Included in SVG exports, but can be turned off, obviously */
    var counts = this.identity_histogram['counts'];
    var num_below_min = this.identity_histogram['num_below_min'];
    var bin_lower_limits = identity_histograms['bin_lower_limits'];
    var bin_width = identity_histograms['bin_width'];
    var min_identity = bin_lower_limits[0];
    var min_percent_identity = identity_histograms['min_percent_identity'];
    var num_bins = counts.length;

    var total_reads = num_below_min + counts.reduce(function(a, b) { return a + b; }, 0);
    var format_int = d3.format(",d");
    var format_pct = function(v) { return (v * 100).toFixed(v < 0.01 ? 2 : 1) + '%'; };
    var format_identity = function(v) { return (+v.toFixed(2)).toString(); };

    var panel_width = this.identity_histogram_width;
    var padding = 6;
    var padding_left = 14;  // room for the '100' label under the left-most bar
    var y_axis_width = 34;
    var axis_height = 18;
    var bars_height = Math.round(this.height * 0.4) + 16;
    var inset_width = padding_left + panel_width + y_axis_width;
    var padding_bottom = 4;  // space between the x-axis labels and the bottom edge of the inset
    var inset_height = padding + bars_height + axis_height + padding_bottom;
    var inset_offset_right = 15;   // distance from the right edge of the coverage plot
    var inset_offset_bottom = 15;  // distance from the bottom of the coverage plot
    var color = this.color;

    var inset = this.samples_svg.append("g")
                        .attr("class", "identity-histogram " + this.name.toLowerCase())
                        .style("pointer-events", "all")
                        .attr("transform", "translate(" + (this.margin.left + this.width - inset_width - inset_offset_right) + "," +
                                                          (this.margin.top + (this.height * this.id) + (10 * this.id) + this.height - inset_height - inset_offset_bottom) + ")");

    inset.append("rect")
         .attr("width", inset_width)
         .attr("height", inset_height)
         .attr("rx", 3)
         .attr("fill", "#FFFFFF")
         .attr("fill-opacity", 0.9)
         .attr("stroke", "#DDDDDD")
         .attr("stroke-width", 0.5);

    var container = inset.append("g").attr("transform", "translate(" + padding_left + "," + padding + ")");

    // horizontal positions are in 'slots': slot 0 is for reads below the first bin, slot 1 is an
    // empty gap, and bins start at slot 2. the axis is reversed, so 100% is on the left and identity
    // decreases towards the right, where reads below the first bin are. slot s spans [x(s + 1), x(s)].
    var x = d3.scale.linear().domain([0, num_bins + 2]).range([panel_width, 0]);
    var slot_of_identity = function(v) { return 2 + (v - min_identity) / bin_width; };
    var slot_width = x(0) - x(1);
    var bar_width = Math.max(1, slot_width - (slot_width > 3 ? 1 : 0));

    var bars = container.append("g");

    bars.append("rect")
        .attr("x", 0)
        .attr("y", 0)
        .attr("width", panel_width)
        .attr("height", bars_height)
        .attr("fill", "#000")
        .attr("fill-opacity", 0.03);

    // a faint red background for reads with 95% identity or higher, which is the conventional
    // species-level cutoff in microbiology. with the reversed axis, it spans from the left edge
    // to the lower limit of the 95% bin
    var species_cutoff = 95;
    if (species_cutoff >= min_identity) {
        bars.append("rect")
            .attr("x", 0)
            .attr("y", 0)
            .attr("width", x(slot_of_identity(species_cutoff)))
            .attr("height", bars_height)
            .attr("fill", "#FF0000")
            .attr("fill-opacity", 0.08)
            .append("title")
            .text("Reads with " + species_cutoff + "% identity or higher (the conventional species-level cutoff)");
    }

    if (total_reads == 0) {
        bars.append("text")
            .attr("x", panel_width / 2)
            .attr("y", bars_height / 2)
            .attr("text-anchor", "middle")
            .attr("font-size", "10px")
            .attr("fill", "#999")
            .text("no reads");
    } else {
        var data = [{'slot': 0, 'count': num_below_min, 'label': '< ' + format_identity(min_identity) + '%', 'below_min': true}];
        for (var i = 0; i < num_bins; i++) {
            var lower = bin_lower_limits[i];
            var label = (i == num_bins - 1 && lower == 100) ? '100%' : '[' + format_identity(lower) + ', ' + format_identity(lower + bin_width) + ')%';
            data.push({'slot': 2 + i, 'count': counts[i], 'label': label, 'below_min': false});
        }

        // when smoothing, bins (but not the '<min' bar) are shown as an area of smoothed fractions. with short
        // reads, percent identities can only take a few discrete values, which leaves some bins systematically
        // empty and makes bars look jittery, which smoothing evens out. the smoothed counts come from the server,
        // which smooths them with `smooth_identity_histogram` in anvio/bamops.py, the same function anvi'o uses
        // to find the peaks of these histograms (e.g., for anvi-profile-blitz and anvi-summarize)
        var smooth = Boolean(state['smooth_identity_histograms']);
        var smoothed_fractions = smooth ? this.identity_histogram['smoothed_counts'].map(function(c) { return c / total_reads; }) : null;

        var max_fraction = smooth ? Math.max(num_below_min / total_reads, d3.max(smoothed_fractions))
                                  : d3.max(data, function(d) { return d.count / total_reads; });
        var y = d3.scale.linear().domain([0, max_fraction]).range([bars_height, 0]).nice();

        // reads below the min percent identity used for profiling were never counted, so we shade
        // that part of the histogram to make it clear that its emptiness is not data
        if (min_percent_identity && min_percent_identity > min_identity) {
            var cutoff_x = x(slot_of_identity(Math.min(min_percent_identity, 100)));
            bars.append("rect")
                .attr("x", cutoff_x)
                .attr("y", 0)
                .attr("width", x(0) - cutoff_x)
                .attr("height", bars_height)
                .attr("fill", "#999")
                .attr("fill-opacity", 0.25)
                .append("title")
                .text("Reads below the --min-percent-identity of " + min_percent_identity + "% were not profiled");

            bars.append("line")
                .attr("x1", cutoff_x).attr("x2", cutoff_x)
                .attr("y1", 0).attr("y2", bars_height)
                .attr("stroke", "#666")
                .attr("stroke-dasharray", "2,2");
        }

        if (smooth) {
            // points are at bin centers, plus the outer edges of the first and last bins so the area
            // spans the full range
            var points = smoothed_fractions.map(function(f, i) { return [x(2 + i + 0.5), f]; });
            points.unshift([x(2), smoothed_fractions[0]]);
            points.push([x(2 + num_bins), smoothed_fractions[num_bins - 1]]);
            points.reverse();  // the x axis is reversed, and monotone interpolation needs increasing x values

            var area = d3.svg.area()
                         .interpolate("monotone")
                         .x(function(p) { return p[0]; })
                         .y0(bars_height)
                         .y1(function(p) { return y(p[1]); });

            var line = d3.svg.line()
                         .interpolate("monotone")
                         .x(function(p) { return p[0]; })
                         .y(function(p) { return y(p[1]); });

            bars.append("path")
                .datum(points)
                .attr("class", "identity-histogram-area")
                .attr("d", area)
                .attr("fill", color)
                .attr("fill-opacity", 0.5);

            bars.append("path")
                .datum(points)
                .attr("d", line)
                .attr("fill", "none")
                .attr("stroke", color)
                .attr("stroke-width", 1.2);
        }

        // in smooth mode, bins are still there as invisible bars, so hovering shows the actual counts
        bars.selectAll(".identity-histogram-bar")
            .data(data)
            .enter()
            .append("rect")
            .attr("class", "identity-histogram-bar")
            .attr("x", function(d) { return x(d.slot + 1); })
            .attr("y", function(d) { return smooth && !d.below_min ? 0 : y(d.count / total_reads); })
            .attr("width", bar_width)
            .attr("height", function(d) { return smooth && !d.below_min ? bars_height : bars_height - y(d.count / total_reads); })
            .attr("fill", function(d) { return d.below_min ? '#888' : color; })
            .attr("fill-opacity", function(d) { return d.below_min ? 0.6 : (smooth ? 0 : 0.7); })
            .append("title")
            .text(function(d) { return d.label + ": " + format_int(d.count) + " reads (" + format_pct(d.count / total_reads) + ")"; });

        var y_axis = d3.svg.axis().scale(y).orient("right").ticks(3).tickFormat(d3.format(".0%"));
        bars.append("g")
            .attr("class", "y axis noselect")
            .attr("transform", "translate(" + (panel_width + 4) + ",0)")
            .call(y_axis);
    }

    // x axis ticks, at the centers of the bins they refer to
    var range = 100 - min_identity;
    var step = [0.5, 1, 2, 2.5, 5, 10, 20, 25, 50].find(function(s) { return range / s <= 4; }) || 50;
    // the first numeric tick is skipped when it would collide with the label of the '<min' bar
    var tick_values = [0.5];
    for (var v = Math.ceil(min_identity / step) * step; v <= 100; v += step) {
        if (Math.abs(x(slot_of_identity(v)) - x(0)) < 28) continue;
        tick_values.push(slot_of_identity(v) + 0.5);
    }

    var x_axis = d3.svg.axis()
                   .scale(x)
                   .orient("bottom")
                   .tickValues(tick_values)
                   .tickSize(3)
                   .tickFormat(function(t) {
                       if (t == 0.5) return '<' + format_identity(min_identity);
                       return format_identity(min_identity + (t - 2.5) * bin_width);
                   });

    container.append("g")
             .attr("class", "x axis noselect")
             .attr("transform", "translate(0," + bars_height + ")")
             .call(x_axis)
             .selectAll("text")
             .attr("font-size", "9px");

    // the number of reads goes to the top-right corner of the bars area, which is almost always empty
    // since most reads have high identity and those bars are on the left
    bars.append("text")
        .attr("class", "noselect")
        .attr("x", panel_width - 3)
        .attr("y", 11)
        .attr("text-anchor", "end")
        .attr("font-size", "10px")
        .attr("fill", "#555")
        .text("n=" + format_int(total_reads));
};

Chart.prototype.showOnly = function(b){
    this.xScale.domain(b); var xS = this.xScale;
    var chart_width = this.width;
    var ySL_indel = this.ySL_indel;
    this.chartContainer.selectAll("path").data([this.coverage]).attr("d", this.area);
    this.gcContainer.selectAll("path").data([this.gc_content]).attr("d", this.gc_line);
    this.lineContainer.select("[name=outside_gene]").data([this.variability_a]).attr("d", this.reverseLine);
    this.lineContainer.select("[name=first_pos]").data([this.variability_b]).attr("d", this.reverseLine);
    this.lineContainer.select("[name=second_pos]").data([this.variability_c]).attr("d", this.reverseLine);
    this.lineContainer.select("[name=third_pos]").data([this.variability_d]).attr("d", this.reverseLine);
    this.textContainer.selectAll(".SNV_text").data(d3.entries(this.competing_nucleotides)).attr("x", function (d) { return xS(0.5+parseInt(d.key)); });
    this.textContainerIndels.selectAll(".indels_text").data(d3.entries(this.indels)).attr("x", function (d) { return xS(0.5+d.value['pos']); });
    this.insertionWhiskerContainer.selectAll(".insertion_size_whisker_stem")
                                  .attr("x1", function (d) { return xS(0.5+d.value['pos']); })
                                  .attr("x2", function (d) { return xS(0.5+d.value['pos']); })
                                  .attr("y1", function (d) { return ySL_indel(0); })
                                  .attr("y2", function (d) { return ySL_indel(Math.min(d.value['count']/d.value['coverage'], 1)); });
    this.insertionWhiskerContainer.selectAll(".insertion_size_whisker_cap")
                                  .attr("x1", function (d) { return Math.max(0, Math.min(chart_width, xS(0.5+d.value['pos']-(d.value['length']/2)))); })
                                  .attr("x2", function (d) { return Math.max(0, Math.min(chart_width, xS(0.5+d.value['pos']+(d.value['length']/2)))); })
                                  .attr("y1", function (d) { return ySL_indel(Math.min(d.value['count']/d.value['coverage'], 1)); })
                                  .attr("y2", function (d) { return ySL_indel(Math.min(d.value['count']/d.value['coverage'], 1)); });
    this.insertionWhiskerContainer.selectAll(".deletion_span")
                                  .attr("x1", function (d) { return Math.max(0, Math.min(chart_width, xS(d.value['span_start']))); })
                                  .attr("x2", function (d) { return Math.max(0, Math.min(chart_width, xS(d.value['span_end']))); });

    let numNucl = $('#brush_end').val()-$('#brush_start').val();
    let mk_font_size = 2000/numNucl;
    if(mk_font_size < 5) mk_font_size = 5;
    if(mk_font_size > 10) mk_font_size = 10;
    this.textContainer.selectAll(".SNV_text").data(d3.entries(this.competing_nucleotides)).attr("font-size", mk_font_size+"px");
    this.textContainerIndels.selectAll(".indels_text").data(d3.entries(this.indels)).attr("font-size", 2*mk_font_size+"px");

    this.chartContainer.select(".x.axis.top").call(this.xAxisTop);
}

function exportInspectSvg() {
    window.URL = (window.URL || window.webkitURL);

    var prefix = {
        xmlns: "http://www.w3.org/2000/xmlns/",
        xlink: "http://www.w3.org/1999/xlink",
        svg:   "http://www.w3.org/2000/svg"
    };

    var chartSvgEl = document.querySelector('#chart-container svg');
    if (!chartSvgEl) {
        toastr.error('Nothing to export — the chart has not been drawn yet.');
        return;
    }

    var chartW = parseFloat(chartSvgEl.getAttribute('width'));

    // getBBox() gives the tight bounding box of rendered content, excluding the large
    // bottom margin reserved for axis labels. This prevents excess whitespace in the
    // export when some sample layers are hidden.
    var contentBox = chartSvgEl.getBBox();
    var contentBottom = contentBox.y + contentBox.height;

    var contextSvgEl = document.querySelector('#context-container svg');
    var contextH = contextSvgEl ? parseFloat(contextSvgEl.getAttribute('height')) : 0;

    var titleHeight = 50;
    var totalH = titleHeight + contentBottom + contextH;

    var merged = document.createElementNS(prefix.svg, 'svg');
    merged.setAttributeNS(prefix.xmlns, "xmlns",       prefix.svg);
    merged.setAttributeNS(prefix.xmlns, "xmlns:xlink", prefix.xlink);
    merged.setAttribute('width', chartW);
    merged.setAttribute('height', totalH);
    merged.setAttribute('viewBox', '0 0 ' + chartW + ' ' + totalH);

    var bg = document.createElementNS(prefix.svg, 'rect');
    bg.setAttribute('width', chartW);
    bg.setAttribute('height', totalH);
    bg.setAttribute('fill', 'white');
    merged.appendChild(bg);

    // Inline the CSS rules that govern axis rendering. Without these, axis paths
    // get fill:black (looking thick). Brush rects are handled via explicit attributes
    // below (after appendLayer) so we don't rely on CSS for their fill/visibility.
    var defs = document.createElementNS(prefix.svg, 'defs');
    var style = document.createElementNS(prefix.svg, 'style');
    style.setAttribute('type', 'text/css');
    style.textContent = [
        '.axis path, .axis line { fill: none; stroke: #aaa; shape-rendering: crispEdges; }',
        'g.context g.axis path { stroke-opacity: 0; }',
        'g.context g.axis line { stroke-opacity: .5; }',
    ].join(' ');
    defs.appendChild(style);

    // Clip path for the chart data area. When the user has zoomed in with the brush,
    // D3 remaps data outside the visible range to x coordinates that fall outside the
    // axis boundaries. Without a clipPath the paths overflow the chart frame in the
    // exported SVG.
    //
    // The clip is applied to individual data path elements (path.chart, path.line,
    // SNV markers) rather than to the whole layer group. This is important because
    // the y-axis groups live in the same layer group but at x positions outside the
    // data column — clipping the group would clip the axes too.
    //
    // Because each data path element sits inside a chartContainer group that is
    // already translated by margin.left in x, the clip rect uses x=0 (not
    // x=margin.left). When SVG evaluates the clip, x=0 in the clip path definition
    // resolves to x=margin.left in the merged SVG coordinate system — exactly the
    // left edge of the data column.
    var clipPath = document.createElementNS(prefix.svg, 'clipPath');
    clipPath.setAttribute('id', 'inspect-chart-clip');
    var clipRect = document.createElementNS(prefix.svg, 'rect');
    clipRect.setAttribute('x', 0);
    clipRect.setAttribute('y', -9999);
    clipRect.setAttribute('width', chart_content_width || (chartW - 100));
    clipRect.setAttribute('height', 99999);
    clipPath.appendChild(clipRect);
    defs.appendChild(clipPath);

    merged.appendChild(defs);

    // Title matching the inspect page header: bold split name + " detailed"
    var title = document.createElementNS(prefix.svg, 'text');
    title.setAttribute('x', chartW / 2);
    title.setAttribute('y', '35');
    title.setAttribute('text-anchor', 'middle');
    title.setAttribute('font-family', 'Roboto, Helvetica, Arial, sans-serif');
    title.setAttribute('font-size', '30px');
    title.setAttribute('font-weight', '300');
    title.setAttribute('fill', '#666');
    var boldSpan = document.createElementNS(prefix.svg, 'tspan');
    boldSpan.setAttribute('font-weight', '700');
    boldSpan.textContent = page_header;
    title.appendChild(boldSpan);
    var restSpan = document.createElementNS(prefix.svg, 'tspan');
    restSpan.textContent = ' detailed';
    title.appendChild(restSpan);
    merged.appendChild(title);

    function appendLayer(svgEl, offsetX, offsetY, opts) {
        if (!svgEl) return;
        var g = document.createElementNS(prefix.svg, 'g');
        g.setAttribute('transform', 'translate(' + offsetX + ',' + offsetY + ')');
        var clone = svgEl.cloneNode(true);
        // remove elements that we don't want in the exported SVG
        if (opts && opts.strip) {
            opts.strip.forEach(function(sel) {
                [].forEach.call(clone.querySelectorAll(sel), function(el) {
                    el.parentNode.removeChild(el);
                });
            });
        }
        // clip some elements (for instance, can pass the coverage chart here to keep only visible parts of it when zoomed)
        if (opts && opts.clipElements) {
            opts.clipElements.forEach(function(sel) {
                [].forEach.call(clone.querySelectorAll(sel), function(el) {
                    el.setAttribute('clip-path', 'url(#inspect-chart-clip)');
                });
            });
        }
        while (clone.firstChild) {
            g.appendChild(clone.firstChild);
        }
        merged.appendChild(g);
    }

    // Clip is applied to specific data path elements only, not to the whole layer group.
    // This keeps the y-axis groups (which live outside the data column in x) unclipped.
    // Sample titles sit in the left margin and must not be clipped.
    // The context layer (gene arrows) is already filtered to the visible range by
    // drawArrows() and does not need clipping.
    appendLayer(chartSvgEl, 0, titleHeight, {clipElements: ['path.chart', 'path.line']});
    appendLayer(document.querySelector('#highlight-boxes svg'), 0, titleHeight);
    appendLayer(document.querySelector('#SNV-boxes svg'), 0, titleHeight, {clipElements: ['.SNV_text', '.indels_text', '.insertion_size_whisker_stem', '.insertion_size_whisker_cap']});
    appendLayer(document.querySelector('#sample-titles svg'), 0, titleHeight);
    appendLayer(contextSvgEl, 0, titleHeight + contentBottom);

    // Brush rects: D3 sets inline styles (visibility:hidden on .background, cursor on both)
    // that prevent correct rendering in standalone SVG viewers. Here we explicitly set the
    // style so every viewer renders them without needing CSS or opacity compositing.
    // .background → light grey: composited equivalent of rgba(0,0,0,0.1) over white,
    //              which is what the live-page CSS actually renders (the lavender rule is
    //              overridden by a more-specific grey rule in charts.css).
    // .extent    → slightly darker grey with a stroke border; composited equivalent of
    //              rgba(0,0,0,0.125) over the background. Shows the zoomed region when
    //              the user has made a selection.
    [].forEach.call(merged.querySelectorAll('.brush rect.background'), function(rect) {
        rect.style.removeProperty('visibility');
        rect.style.removeProperty('cursor');
        rect.setAttribute('fill', 'rgb(230,230,230)');
        // g.x.brush has no transform, so moving rect.background to the first child of the
        // parent context group keeps it at the same position but paints it before the axis,
        // letting tick marks render on top of the background rather than behind it.
        var contextGroup = rect.parentNode.parentNode;
        contextGroup.insertBefore(rect, contextGroup.firstChild);
    });
    [].forEach.call(merged.querySelectorAll('.brush rect.extent'), function(rect) {
        rect.style.removeProperty('cursor');
        rect.setAttribute('fill', 'rgb(201,201,201)');
        rect.setAttribute('stroke', 'rgb(130,130,130)');
        rect.setAttribute('stroke-width', '1');
    });

    var doctype = '<?xml version="1.0" standalone="no"?><!DOCTYPE svg PUBLIC "-//W3C//DTD SVG 1.1//EN" "http://www.w3.org/Graphics/SVG/1.1/DTD/svg11.dtd">';
    var svgStr = doctype + (new XMLSerializer()).serializeToString(merged);

    var filename = (page_header || 'inspect').replace(/[^a-z0-9]/gi, '_') + '.svg';
    var url = window.URL.createObjectURL(new Blob([svgStr], { "type": "text\/xml" }));
    var a = document.createElement("a");
    document.body.appendChild(a);
    a.setAttribute("download", filename);
    a.setAttribute("href", url);
    a.style["display"] = "none";
    a.click();
    document.body.removeChild(a);

    setTimeout(function() { window.URL.revokeObjectURL(url); }, 10);
}
